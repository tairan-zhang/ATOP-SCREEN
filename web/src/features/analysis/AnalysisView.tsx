import { ParameterDisclosure } from "../../components/ParameterDisclosure";
import { Card } from "../../../vendor/beui/components/motion/card";
import { Button } from "../../../vendor/beui/components/motion/button/base";
import { Input } from "../../../vendor/beui/components/motion/input";
import { useEffect, useRef, useState } from "react";
import type { ChangeEvent, FormEvent } from "react";
import type { FileInspection, ProcessResult } from "@atop-screen/ipc-contracts";
import { desktopApi } from "../../services/desktop-api";
import type { RunAnalysisOperation } from "../../domain/analysis-operation";
import { rIntegerMax } from "../../domain/analysis-settings";
import { fileName } from "../../domain/format";
import { Icon } from "../../components/Icon";
import { ProcessingIndicator } from "../../components/ProcessingIndicator";
import { ReplicatePairingEditor } from "./ReplicatePairingEditor";
import { CheckboxField, MultiSelectField, NumberField, SelectField } from "../../components/FormFields";
import { ErrorBanner } from "../../components/WorkspacePrimitives";
import { comparisonModeLabels, describeScreenDesign, screenSettingsIssue, type AnalysisValues, type ScreenDraft } from "./screenForm";
import screenMatrixFormats from "../../../../packages/analysis-engine/inst/worker/screen-matrix-formats.json";

const screenExtensions = Object.keys(screenMatrixFormats);
const screenFileAccept = screenExtensions.map(extension => `.${extension}`).join(",");
const screenFormatLabel = new Intl.ListFormat("en", { type: "disjunction" })
  .format(screenExtensions.map(extension => extension.toUpperCase()));

export type AnalysisRunMetadata = {
  analysisName: string;
  config: Record<string, unknown>;
  sourcePath: string;
  inspection: FileInspection;
};

type Props = {
  draft: ScreenDraft;
  onDraftChange: (update: (draft: ScreenDraft) => ScreenDraft) => void;
  onAnalysis: (result: ProcessResult, metadata: AnalysisRunMetadata) => Promise<void>;
  runOperation: RunAnalysisOperation;
  operationBusy: boolean;
  onInspect: (path: string) => Promise<void>;
  inspecting: boolean;
  inspectionError: string;
  onProgress: (message: string) => void;
  projectName: string;
};

export function AnalysisView({
  draft, onDraftChange, onAnalysis, runOperation, operationBusy, onInspect,
  inspecting, inspectionError, onProgress, projectName,
}: Props) {
  const fileInput = useRef<HTMLInputElement>(null);
  const { path, expectedInputSha256, inspection, values, withMageck, analysisName } = draft;
  const [activity, setActivity] = useState<"preview" | "analysis" | null>(null);
  const busy = activity !== null;
  const [error, setError] = useState("");

  const [preview, setPreview] = useState<{ key: string; message: string } | null>(null);
  const previewKey = JSON.stringify([path, expectedInputSha256, values]);
  async function previewRetention() {
    if (busy || operationBusy || inspecting || !path || !inspection || validationIssue) return;
    setActivity("preview");
    setPreview(null);
    setError("");
    try {
      await runOperation(async request => {
        const counts = await request({ command: "preview_ncs", path, expectedInputSha256,
          parameters: { ...values, sequence_col: values.sequence_col || null } });
        const message = `${counts.retainedGuides.toLocaleString()} of ${counts.unfilteredGuides.toLocaleString()} guides retained · ${counts.scoreableGenes.toLocaleString()} of ${counts.unfilteredGenes.toLocaleString()} genes scoreable`;
        setPreview({ key: previewKey, message });
      });
    } catch (e) {
      setError(e instanceof Error ? e.message : String(e));
    } finally {
      setActivity(null);
    }
  }

  function updateValue<K extends keyof AnalysisValues>(key: K, value: AnalysisValues[K]) {
    onDraftChange(current => ({ ...current, values: { ...current.values, [key]: value } }));
  }

  const allowDrop = !busy && !operationBusy && !inspecting && desktopApi.isDesktop();
  useEffect(() => {
    if (!allowDrop) return;
    return window.atop?.files.onDrop("screen", (selected, message) => {
      setError(message);
      if (selected) void onInspect(selected).catch(error => setError(String(error)));
    });
  }, [allowDrop, onInspect]);

  async function chooseFile() {
    setError("");
    try {
      const selected = await desktopApi.pickScreenFile();
      if (selected) await onInspect(selected);
      else if (!desktopApi.isDesktop()) fileInput.current?.click();
    } catch (requestError) {
      setError(requestError instanceof Error ? requestError.message : String(requestError));
    }
  }

  function handleBrowserFile(event: ChangeEvent<HTMLInputElement>) {
    if (event.target.files?.[0]) setError("Open the file in ATOP SCREEN.");
  }

  async function runAnalysis(event: FormEvent<HTMLFormElement>) {
    event.preventDefault();
    if (!path) {
      setError("Choose a data file first.");
      return;
    }
    if (busy || operationBusy || inspecting || !inspection || validationIssue) return;
    const parameters = {
      ...values,
      sequence_col: values.sequence_col || null,
      diff_score_col1: values.diff_score_col1 || null,
      diff_score_col2: values.diff_score_col2 || null,
      run_mageck: !values.skip_normalization && withMageck,
    };
    setActivity("analysis");
    setError("");
    onProgress("Running analysis…");
    try {
      await runOperation(async request => {
        const result = await request({
          command: "process_data",
          path,
          expectedInputSha256,
          parameters,
          allowMageckFailure: true,
        });
        onProgress("Analysis complete.");
        await onAnalysis(result, {
          analysisName: analysisName.trim() || projectName,
          config: parameters,
          sourcePath: path,
          inspection,
        });
      });
    } catch (requestError) {
      setError(requestError instanceof Error ? requestError.message : String(requestError));
      onProgress("Analysis failed.");
    } finally {
      setActivity(null);
    }
  }

  const columns = inspection?.columns ?? [];
  const design = describeScreenDesign(values, columns);
  const { identifierOptions, countColumns } = design;
  const treatmentColumns = values.condition1_replicate_cols;
  const controlColumns = values.condition2_replicate_cols;
  const precomputed = design.mode === "precomputed";
  const paired = design.mode === "paired";
  const groupMeans = design.mode === "group_means";
  const validationIssue = inspection ? design.error || screenSettingsIssue(values, design.ncsEnabled) : "";
  const problem = inspectionError || validationIssue || error;

  if (!inspection) return <section className="import-view" data-file-drop={allowDrop ? "screen" : undefined}>
    <div className="import-symbol"><Icon name="database" size={48}/></div>
    <h2>Import a Count Matrix</h2>
    <p>{desktopApi.isDesktop() ? "Drop a file here or choose one" : "Choose a file"} to preview its contents.</p>
    <div className="file-picker">
      <Button variant="primary" type="button" disabled={busy || operationBusy || inspecting} onClick={() => void chooseFile()}>
        {inspecting ? <ProcessingIndicator label="Reading file…"/> : <><Icon name="open"/>Choose Data File…</>}
      </Button>
    </div>
    <small>{screenFormatLabel}</small>
    <input hidden type="file" accept={screenFileAccept} onChange={handleBrowserFile} ref={fileInput}/>
    {problem && <ErrorBanner message={problem}/>}
  </section>;

  return <div className="workspace-view">
    <Card size="compact" className="parameter-card"><h2>{precomputed ? "Score matrix" : "Count matrix"}</h2>
      <div className="file-picker" data-file-drop={allowDrop ? "screen" : undefined}>
        <span className="file-picker__name" title={path}><Icon name="file"/><span>{fileName(path)}</span></span>
        <Button variant="secondary" size="sm" disabled={busy || operationBusy || inspecting}
          onClick={() => void chooseFile()}>{inspecting ? "Reading…" : "Change File…"}</Button>
      </div>
      <input hidden type="file" accept={screenFileAccept} onChange={handleBrowserFile} ref={fileInput}/>
    </Card>
    {inspectionError && <ErrorBanner message={inspectionError}/>}
    {inspection && <form className="analysis-form" onSubmit={event => void runAnalysis(event)}>
      <Card size="compact" className="parameter-card"><h2>Column mapping</h2><div className="field-grid id-mapping">
        <SelectField label="sgRNA identifier" value={values.gRNA_col} options={identifierOptions} onChange={v => updateValue("gRNA_col",v)}/>
        <SelectField label="Gene identifier" value={values.gene_col} options={identifierOptions} onChange={v => updateValue("gene_col",v)}/>
        <SelectField label="Guide sequence" value={values.sequence_col || "__none__"} options={["__none__",...identifierOptions]} optionLabels={{__none__:"Not supplied"}} onChange={v => updateValue("sequence_col",v === "__none__" ? "" : v)}/>
      </div></Card>
      {precomputed ? <Card size="compact" className="parameter-card"><h2>Differential scores</h2>
        <div className="field-grid">
          <SelectField label="First score" value={values.diff_score_col1} options={countColumns} onChange={v => updateValue("diff_score_col1", v)}/>
          <SelectField label="Second score" value={values.diff_score_col2} options={countColumns} onChange={v => updateValue("diff_score_col2", v)}/>
        </div>
      </Card> : <Card size="compact" className="parameter-card"><h2>Sample groups</h2><div className="field-grid">
        <SelectField label="LFC comparison" value={values.comparison_mode} onChange={v => updateValue("comparison_mode", v)}
          options={Object.keys(comparisonModeLabels)} optionLabels={comparisonModeLabels}/>
        <MultiSelectField label="Endpoint / treatment counts" values={treatmentColumns} options={countColumns} onChange={v => updateValue("condition1_replicate_cols",v)}/>
        <MultiSelectField label="Baseline / control counts" values={controlColumns} options={countColumns} onChange={v => updateValue("condition2_replicate_cols",v)}/>
      </div>{paired ? <ReplicatePairingEditor control={controlColumns} treatment={treatmentColumns} disabled={busy} warning={design.pairingWarning}
        onTreatmentChange={v => updateValue("condition1_replicate_cols",v)} onControlChange={v => updateValue("condition2_replicate_cols",v)}/> : <p>{groupMeans ? "LFC uses group means. NCS requires replicate contrasts." : "Each endpoint is compared with the same baseline."}</p>}
      </Card>}
      {design.ncsEnabled && <Card size="compact" className="parameter-card"><h2>N-group Concordance Score</h2>
        
        <div className="field-grid">
          <NumberField label="NCS cutoff" value={values.ncs_threshold} max={1} step="any" onChange={v => updateValue("ncs_threshold",v)}/>
        </div>
        <Button type="button" variant="secondary" size="sm" disabled={busy || operationBusy || inspecting || Boolean(validationIssue)} onClick={() => void previewRetention()}>
          {activity === "preview" ? <ProcessingIndicator label="Preparing preview…"/> : "Preview NCS Retention"}
        </Button>
        {preview?.key === previewKey && <p role="status">{preview.message}</p>}
        <ParameterDisclosure label="NCS scales"><div className="field-grid">
          <NumberField label="Direction dead zone (δ₀)" value={values.ncs_delta0} step="any" onChange={v => updateValue("ncs_delta0",v)}/>
          <NumberField label="Magnitude scale (δ₁)" exclusiveMin value={values.ncs_delta1} step="any" onChange={v => updateValue("ncs_delta1",v)}/>
          <NumberField label="Stability scale (δ₂)" exclusiveMin value={values.ncs_delta2} step="any" onChange={v => updateValue("ncs_delta2",v)}/>
        </div></ParameterDisclosure>
      </Card>}
      <Card size="compact" className="parameter-card"><Input label="Analysis name" placeholder={projectName} maxLength={120} value={analysisName} onChange={analysisName => onDraftChange(current => ({ ...current, analysisName }))}/>
        <ParameterDisclosure label="Permutation settings"><div className="field-grid">
          <SelectField label="Permutation engine" options={["cpp","r_parallel"]} optionLabels={{cpp:"C++17",r_parallel:"R parallel"}} value={values.user_engine_choice} onChange={v => updateValue("user_engine_choice",v)}/>
          <NumberField label="Permutation seed" max={rIntegerMax} value={values.permutation_seed} onChange={v => updateValue("permutation_seed",v)}/>
          <NumberField label="Permutations" max={rIntegerMax} value={values.N_perm} onChange={v => updateValue("N_perm",v)}/>
          {!precomputed && <NumberField label="LFC pseudo-count" value={values.pseudo_count_lfc} step="any" onChange={v => updateValue("pseudo_count_lfc",v)}/>}
          <NumberField label="Minimum sgRNAs per gene (0 = no cutoff)" min={0} max={rIntegerMax} value={values.min_sgrna_threshold} onChange={v => updateValue("min_sgrna_threshold",v)}/>
        </div></ParameterDisclosure>
        {!precomputed && <CheckboxField checked={withMageck} label="Run MAGeCK RRA" onChange={withMageck => onDraftChange(current => ({ ...current, withMageck }))}/>}
        <div className="actions run-action"><Button type="submit" disabled={operationBusy || busy || inspecting || Boolean(validationIssue)}>{activity === "analysis" ? <ProcessingIndicator label="Running analysis…"/> : "Start Analysis"}</Button></div>
      </Card></form>}
    {!inspectionError && problem && <ErrorBanner message={problem}/>}
  </div>;
}
