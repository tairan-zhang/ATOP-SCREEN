import { ParameterDisclosure } from "../../components/ParameterDisclosure";
import { Card } from "../../../vendor/beui/components/motion/card";
import { Button } from "../../../vendor/beui/components/motion/button/base";
import { useRef, useState } from "react";
import type { ChangeEvent } from "react";
import type { GseaResult, GseaRunSettings, ProcessResult } from "@atop-screen/ipc-contracts";
import { gseaSettingsIssue, selectGseaInput, type GseaDraft } from "./gseaForm";
import { desktopApi } from "../../services/desktop-api";
import type { RunAnalysisOperation } from "../../domain/analysis-operation";
import { rIntegerMax } from "../../domain/analysis-settings";
import { fileName } from "../../domain/format";
import { DataTable } from "../../components/DataTable";
import { Icon } from "../../components/Icon";
import { ProcessingIndicator } from "../../components/ProcessingIndicator";
import { NumberField, SelectField } from "../../components/FormFields";
import { ErrorBanner, Prerequisite } from "../../components/WorkspacePrimitives";

type Props = {
  draft: GseaDraft;
  onDraftChange: (update: (draft: GseaDraft) => GseaDraft) => void;
  analysis: ProcessResult | null;
  screenCheckpointMissing: boolean;
  onGsea: (result: GseaResult, metadata: GseaRunSettings) => Promise<void>;
  runOperation: RunAnalysisOperation;
  operationBusy: boolean;
  onProgress: (message: string) => void;
};

export function GseaView({ analysis, screenCheckpointMissing, draft, onDraftChange, onGsea, runOperation, operationBusy, onProgress }: Props) {
  const fileInput = useRef<HTMLInputElement>(null);
  const { gmtPath, expectedInputSha256, config } = draft;
  const { permutation_seed: seed, clp_n_permutations: permutations, clp_pvalue_cutoff: pCutoff,
    clp_min_gene_set_size: minSize, max_gene_set_size: maxSize, clp_by: algorithm } = config;
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState("");
  const screenIssue = !analysis ? "Run Screen analysis before enrichment."
    : screenCheckpointMissing ? "Rerun Screen analysis to restore enrichment." : "";
  const settingsIssue = gseaSettingsIssue(config);

  function updateConfig<K extends keyof GseaDraft["config"]>(field: K, value: GseaDraft["config"][K]) {
    onDraftChange(current => ({ ...current, config: { ...current.config, [field]: value } }));
  }

  async function chooseGmt() {
    try {
      const selected = await desktopApi.pickGmtFile();
      if (selected) {
        onDraftChange(current => selectGseaInput(current, selected));
        setError("");
      }
      else if (!desktopApi.isDesktop()) fileInput.current?.click();
    } catch (requestError) {
      setError(requestError instanceof Error ? requestError.message : String(requestError));
    }
  }

  function browserGmt(event: ChangeEvent<HTMLInputElement>) {
    if (event.target.files?.[0]) setError("Open the GMT file in the ATOP-SCREEN desktop app to run enrichment.");
  }

  async function runGsea() {
    if (screenIssue) {
      setError(screenIssue);
      return;
    }
    if (!gmtPath) {
      setError("Select a GMT gene-set file first.");
      return;
    }
    if (settingsIssue) return;
    setBusy(true);
    setError("");
    onProgress("Running clusterProfiler GSEA…");
    try {
      await runOperation(async request => {
        const result = await request({ command: "gsea", gmtPath, expectedInputSha256, parameters: config });
        onProgress("GSEA completed. Pathway results are available.");
        await onGsea(result, { gmtPath, config });
      });
    } catch (requestError) {
      setError(requestError instanceof Error ? requestError.message : String(requestError));
      onProgress("GSEA stopped with an error");
    } finally {
      setBusy(false);
    }
  }

  return (
    <div className="workspace-view">
      {screenIssue && <Prerequisite>{screenIssue}</Prerequisite>}
      <Card size="compact" className="gsea-form parameter-card">
        <h2>Gene sets</h2>
        <div className="file-picker">
          {gmtPath && <span className="file-picker__name" title={gmtPath}><Icon name="file" size={16}/><span>{fileName(gmtPath)}</span></span>}
          <Button variant={gmtPath ? "secondary" : "primary"} size="sm" disabled={operationBusy || busy} onClick={() => void chooseGmt()} type="button">
            {gmtPath ? "Change file" : "Choose local GMT"}
          </Button>
          <input accept=".gmt" hidden onChange={browserGmt} ref={fileInput} type="file" />
        </div>
        <ParameterDisclosure label="GSEA parameters"><div className="field-grid">
          <SelectField label="Algorithm" value={algorithm} options={["multilevel", "permute"]} optionLabels={{multilevel:"Multilevel",permute:"Permutation"}} onChange={value => updateConfig("clp_by", value)} />
          <NumberField label="Permutation seed" max={rIntegerMax} value={seed} onChange={value => updateConfig("permutation_seed", value)}/>
          {algorithm === "permute" && <NumberField label="Permutations" min={1} max={rIntegerMax} value={permutations} onChange={value => updateConfig("clp_n_permutations", value)} />}
          <NumberField label="P-value cutoff" max={1} value={pCutoff} step="0.01" onChange={value => updateConfig("clp_pvalue_cutoff", value)} />
          <NumberField label="Minimum gene-set size" min={1} max={rIntegerMax} value={minSize} onChange={value => updateConfig("clp_min_gene_set_size", value)} />
          <NumberField label="Maximum gene-set size" min={1} max={rIntegerMax} value={maxSize} onChange={value => updateConfig("max_gene_set_size", value)} />
        </div></ParameterDisclosure>
        <div className="actions run-action"><Button disabled={operationBusy || busy || Boolean(screenIssue || settingsIssue) || !gmtPath} onClick={() => void runGsea()} type="button">
          {busy ? <ProcessingIndicator label="Running GSEA…" /> : <><Icon name="play" />Run GSEA</>}
        </Button></div>
      </Card>
      {(error || settingsIssue) && <ErrorBanner message={error || settingsIssue} />}
    </div>
  );
}

export function GseaResultsView({ gsea }: { gsea: GseaResult | null }) {
  return <div className="workspace-view">{!gsea ? <Prerequisite>Run GSEA to see pathway results.</Prerequisite> : <div className="result-stack"><Card size="compact"><div className="result-card-heading"><div><h2>Positive pathways</h2></div><span className="count-badge">{gsea.positive.length}</span></div><DataTable rows={gsea.positive} empty="No positive pathways were returned." /></Card><Card size="compact"><div className="result-card-heading"><div><h2>Negative pathways</h2></div><span className="count-badge">{gsea.negative.length}</span></div><DataTable rows={gsea.negative} empty="No negative pathways were returned." /></Card></div>}</div>;
}
