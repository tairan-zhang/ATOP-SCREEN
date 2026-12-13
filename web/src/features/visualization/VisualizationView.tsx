import { ParameterDisclosure } from "../../components/ParameterDisclosure";
import { Card } from "../../../vendor/beui/components/motion/card";
import { Button } from "../../../vendor/beui/components/motion/button/base";
import { useMemo, useState } from "react";
import type { Artifact, GseaResult, ProcessResult, VisualizationResult } from "@atop-screen/ipc-contracts";
import { isPrecomputedScreen, plotDimensions, plotTypesInSection, type PlotSection } from "../../domain/analysis-settings";
import type { RunAnalysisOperation } from "../../domain/analysis-operation";
import { Icon } from "../../components/Icon";
import { ProcessingIndicator } from "../../components/ProcessingIndicator";
import { CheckboxField, ColorField, NumberField, SelectField, TextField } from "../../components/FormFields";
import { SearchableMultiSelectField } from "../../components/SearchableMultiSelectField";
import { SearchableSelectField } from "../../components/SearchableSelectField";
import { ErrorBanner, Prerequisite } from "../../components/WorkspacePrimitives";

import { changePlotDirection, derivePlotInput, plotNumberInputs, plotNumericIssue, plotPathwayOptions, selectPlotPathways, type PlotDraft } from "./plotForm";

type Props = {
  analysis: ProcessResult | null;
  gsea: GseaResult | null;
  screenCheckpointMissing: boolean;
  pathwayCheckpointMissing: boolean;
  draft: PlotDraft;
  onDraftChange: (update: (draft: PlotDraft) => PlotDraft) => void;
  onRenderStart: () => void;
  onProgress: (message: string) => void;
  onVisualization: (result: VisualizationResult, artifact: Artifact) => Promise<void>;
  runOperation: RunAnalysisOperation;
  operationBusy: boolean;
  plotSection: PlotSection;
};

function unique(values: string[]) { return [...new Set(values.filter(Boolean))]; }

export function VisualizationView({
  analysis, gsea, screenCheckpointMissing, pathwayCheckpointMissing, draft, onDraftChange, onRenderStart, onProgress,
  onVisualization, runOperation, operationBusy, plotSection,
}: Props) {
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState("");
  const parameters = analysis?.summary.parameters as Record<string, unknown> | undefined;
  const precomputed = isPrecomputedScreen(parameters);
  const geneColumn = typeof parameters?.gene_col === "string" ? parameters.gene_col : "Gene";
  const geneOptions = useMemo(() => unique((analysis?.tables.genes ?? []).map((row) => String(row[geneColumn] ?? ""))), [analysis, geneColumn]);
  const pairedCounts = analysis?.pairedCountColumns;
  const countColumns = pairedCounts?.columns ?? [];
  const pathways = useMemo(() => plotPathwayOptions(gsea, draft.direction), [draft.direction, gsea]);
  const pathwayOptions = pathways.map(option => option.pathwayId);
  const isSgrna = plotSection === "sgrna";
  const isPathway = plotSection === "pathway";
  const { parameters: parametersForPlot, highlightOptions } = derivePlotInput(draft, pairedCounts, pathways);
  const numericInputs = plotNumberInputs(parametersForPlot);
  const {
    plotType, direction, targetGene, condition1Column, condition2Column,
    pathwayIds, pathwayColors, labelGenes, knownGenes, highlightedGenes, subplotType, showNes, showPvalue,
    pvalueType, showRankExplanation, rankPositiveLabel, rankNegativeLabel,
    colUp, colDown, colNs, gradientLow, gradientHigh, positiveColor, negativeColor,
    condition1Color, condition2Color, connectingLineColor,
  } = parametersForPlot;

  function updateField<K extends keyof PlotDraft>(key: K, value: PlotDraft[K]) {
    onDraftChange(current => ({ ...current, [key]: value }));
  }

  function numberFields(group: keyof typeof numericInputs) {
    return numericInputs[group].map(({ field, ...input }) =>
      <NumberField key={plotType + ":" + field} {...input} onChange={value => updateField(field, value)} />);
  }

  function changeDirection(next: string) {
    onDraftChange(current => changePlotDirection(current, next));
  }

  function changeType(next: string) {
    onDraftChange(current => ({ ...current, plotType: next, ...plotDimensions(next) }));
  }

  function changePathwayColor(index: number, color: string) {
    updateField("pathwayColors", pathwayColors.map((value, i) => i === index ? color : value));
  }

  function changePathways(ids: string[]) {
    onDraftChange(current => {
      const selected = selectPlotPathways(current, ids);
      const { parameters } = derivePlotInput(selected, pairedCounts, pathways);
      return { ...selected, highlightedGenes: parameters.highlightedGenes };
    });
  }

  const prerequisite = !analysis ? "No analysis results available."
    : screenCheckpointMissing ? "The original analysis is unavailable. You can still view saved results."
    : isSgrna && precomputed ? "Paired sgRNA plots require normalized counts."
    : isPathway && !gsea ? "Run GSEA to plot pathways."
    : isPathway && pathwayCheckpointMissing ? "The original pathway analysis is unavailable. You can still view saved results."
    : "";
  const numberIssue = plotNumericIssue(numericInputs);
  const issue = prerequisite || (isSgrna && (!targetGene || !condition1Column || !condition2Column || condition1Column === condition2Column)
      ? "Select a gene and two different count columns."
    : plotType === "gsea_running" && pathwayIds.length === 0 ? "Select a pathway to plot its enrichment curve."
    : numberIssue);
  const problem = error || (!prerequisite && numberIssue);

  async function createVisualization() {
    if (operationBusy || busy) return;
    if (issue) return setError(issue);
    setBusy(true);
    setError("");
    onRenderStart();
    onProgress("Creating figure…");
    try {
      await runOperation(async request => {
        const result = await request({ command: "visualize", parameters: {
          ...parametersForPlot,
          targetGene: targetGene || null,
          condition1Column: condition1Column || null,
          condition2Column: condition2Column || null,
        } });
        const pathwayScope = pathwayIds.length ? pathwayIds.slice(0, 2).join("-") : direction;
        const scope = isSgrna ? `gene-${targetGene}` : isPathway ? `pathway-${pathwayScope}` : `genes-${direction}`;
        const artifact = { id: `visualization-${Date.now()}`, title: result.title, downloadLabel: `${plotType}_${scope}`, paths: result.assets };
        onProgress("Figure created.");
        await onVisualization(result, artifact);
      });
    } catch (requestError) {
      setError(requestError instanceof Error ? requestError.message : String(requestError));
      onProgress("Couldn’t create the figure.");
    } finally {
      setBusy(false);
    }
  }

  const plotTypes = plotTypesInSection(plotSection);
  const disabled = operationBusy || busy || Boolean(issue);
  return <div className="workspace-view visualization-view">
    {prerequisite && <Prerequisite>{prerequisite}</Prerequisite>}
    <Card size="compact" className="parameter-card visualization-panel">
      <div className="visualization-settings-grid">
        <SelectField label="Figure type" onChange={changeType} optionLabels={{ gene_volcano: "Gene volcano", gene_ranking: "Gene score ranking", gsea_lollipop: "GSEA pathway ranking", gsea_running: "GSEA enrichment curve", sgrna_paired: "sgRNA paired" }} options={plotTypes} value={plotType} />
        {isSgrna && !precomputed ? <>
          <SearchableSelectField disabled={!analysis} label="Target gene" onChange={value => updateField("targetGene", value)} options={geneOptions} placeholder="Select a gene" value={targetGene} />
          <SelectField disabled={!analysis} label="First group" onChange={value => updateField("condition1Column", value)} options={countColumns} placeholder="Select a count column" value={condition1Column} />
          <SelectField disabled={!analysis} label="Second group" onChange={value => updateField("condition2Column", value)} options={countColumns} placeholder="Select a different count column" value={condition2Column} />
          <SelectField label="Count axis" value={parametersForPlot.pairedCountScale} options={["linear", "log10p1"]} optionLabels={{ linear: "Linear", log10p1: "Log10(count + 1)" }} onChange={value => updateField("pairedCountScale", value)} />
          <CheckboxField label="Show sgRNA numbers" checked={parametersForPlot.showSgrnaNumbers}
            onChange={value => updateField("showSgrnaNumbers", value)} />
          <SelectField label="Dashed lines" value={parametersForPlot.pairedDashDirection}
            options={["none", "increase", "decrease"]}
            optionLabels={{ none: "None", increase: "Increases (second > first)", decrease: "Decreases (second < first)" }}
            onChange={value => updateField("pairedDashDirection", value)} />
        </> : null}
        {plotType === "gene_volcano" ? <>
          <SelectField label="Volcano significance" value={parametersForPlot.volcanoStatistic} options={["bh", "nominal"]} optionLabels={{ bh: "BH-adjusted P (within direction)", nominal: "Nominal P" }} onChange={value => updateField("volcanoStatistic", value)} />
          {numberFields("settings")}
          <SearchableMultiSelectField label="Gene labels" onChange={value => updateField("labelGenes", value)} options={geneOptions} placeholder="Select genes to label" searchPlaceholder="Search gene symbols…" values={labelGenes} />
        </> : null}
        {plotType === "gene_ranking" ? <>
          <SelectField label="Direction" onChange={changeDirection} optionLabels={{ positive: "Positive score", negative: "Negative score" }} options={["positive", "negative"]} value={direction} />
          {numberFields("settings")}
          <SearchableMultiSelectField label="Genes to mark (*)" onChange={value => updateField("knownGenes", value)} options={geneOptions} placeholder="Select genes to mark" searchPlaceholder="Search gene symbols…" values={knownGenes} />
        </> : null}
        {plotType === "gsea_lollipop" ? <>
          <SelectField label="Direction" onChange={changeDirection} optionLabels={{ positive: "Positive pathways", negative: "Negative pathways" }} options={["positive", "negative"]} value={direction} />
          {numberFields("settings")}
        </> : null}
        {plotType === "gsea_running" ? <>
          <SelectField label="Direction" onChange={changeDirection} optionLabels={{ positive: "Positive pathways", negative: "Negative pathways" }} options={["positive", "negative"]} value={direction} />
          <SearchableMultiSelectField disabled={!gsea} emptyMessage="No matching pathway" label="Pathways" onChange={changePathways} options={pathwayOptions} placeholder="Select pathways" searchPlaceholder="Search pathways…" values={pathwayIds} />
          <SearchableMultiSelectField label="Highlight genes" onChange={value => updateField("highlightedGenes", value)} options={highlightOptions} placeholder={pathwayIds.length ? "Select genes to highlight" : "Select a pathway first"} searchPlaceholder="Search gene symbols…" values={highlightedGenes} />
          <SelectField label="Plot content" onChange={value => updateField("subplotType", Number(value))} optionLabels={{ "1": "Enrichment score", "2": "Score + pathway hits", "3": "Score + hits + ranked list" }} options={["1", "2", "3"]} value={String(subplotType)} />
        </> : null}
      </div>
      <ParameterDisclosure label="Colors" defaultOpen>
        <div className="visualization-appearance-grid">
          {plotType === "gene_volcano" ? <>
            <ColorField label="Enriched genes" onChange={value => updateField("colUp", value)} value={colUp} />
            <ColorField label="Depleted genes" onChange={value => updateField("colDown", value)} value={colDown} />
            <ColorField label="Neutral genes" onChange={value => updateField("colNs", value)} value={colNs} />
          </> : null}
          {plotType === "gene_ranking" ? <>
            <ColorField label="Short bars" onChange={value => updateField("gradientLow", value)} value={gradientLow} />
            <ColorField label="Long bars" onChange={value => updateField("gradientHigh", value)} value={gradientHigh} />
          </> : null}
          {plotType === "gsea_lollipop" ? <>
            <ColorField label="Positive pathways" onChange={value => updateField("positiveColor", value)} value={positiveColor} />
            <ColorField label="Negative pathways" onChange={value => updateField("negativeColor", value)} value={negativeColor} />
          </> : null}
          {plotType === "gsea_running" ? pathwayIds.length ? pathwayIds.map((pathway, index) => <ColorField key={pathway} label={pathway} onChange={color => changePathwayColor(index, color)} value={pathwayColors[index]} />) : <p className="visualization-color-empty">Select a pathway to edit its color.</p> : null}
          {plotType === "sgrna_paired" ? <>
            <ColorField label="First group points" onChange={value => updateField("condition1Color", value)} value={condition1Color} />
            <ColorField label="Second group points" onChange={value => updateField("condition2Color", value)} value={condition2Color} />
            <ColorField label="Connecting line" onChange={value => updateField("connectingLineColor", value)} value={connectingLineColor} />
          </> : null}
        </div>
      </ParameterDisclosure>
      {plotType === "gsea_running" ? <ParameterDisclosure label="Enrichment annotations" defaultOpen>
        <div className="visualization-appearance-grid">
          <CheckboxField checked={showNes} label="Show NES" onChange={value => updateField("showNes", value)} />
          <CheckboxField checked={showPvalue} label="Show P value" onChange={value => updateField("showPvalue", value)} />
          <SelectField disabled={!showPvalue} label="P-value type" onChange={value => updateField("pvalueType", value)} optionLabels={{ "p.adjust": "Adjusted P", pvalue: "Raw P" }} options={["p.adjust", "pvalue"]} value={pvalueType} />
          {numberFields("legend")}
          {subplotType === 3 ? <>
            <CheckboxField checked={showRankExplanation} label="Explain ranked list" onChange={value => updateField("showRankExplanation", value)} />
            <TextField label="Positive-rank label" onChange={value => updateField("rankPositiveLabel", value)} value={rankPositiveLabel} />
            <TextField label="Negative-rank label" onChange={value => updateField("rankNegativeLabel", value)} value={rankNegativeLabel} />
          </> : null}
        </div>
      </ParameterDisclosure> : null}
      {isSgrna && !prerequisite && !countColumns.length ? <div className="inline-notice"><Icon name="info" size={14} /> No count columns available.</div> : null}
    </Card>
    <Card size="compact" className="parameter-card visualization-panel visualization-output-panel"><header className="visualization-panel__header"><div><h2>Output</h2></div></header>
      <div className="visualization-output-grid">{numberFields("output")}</div>
      {issue && !prerequisite && !numberIssue && <p role="status">{issue}</p>}
      <div className="reference-primary-action"><Button className="primary-button primary-button-large" disabled={disabled} onClick={() => void createVisualization()} type="button">{busy ? <ProcessingIndicator label="Creating figure…" /> : <><Icon name="image" />Create Figure</>}</Button></div>
    </Card>
    {problem ? <ErrorBanner message={problem} /> : null}
  </div>;
}
