import type { GseaResult, PairedCountColumns, PathwayHighlightOption, VisualizationResult } from "@atop-screen/ipc-contracts";
import {
  pathwayCurveColor, plotDimensions, plotNumericBounds, plotSectionForType, plotTypesInSection,
  rankingColors, rIntegerMax, visualizationDefaults as defaults, type PlotSection,
} from "../../domain/analysis-settings";

const baseDraft = {
  ...defaults,
  title: null as string | null,
  targetGene: "",
  condition1Column: "",
  condition2Column: "",
  pathwayIds: [] as string[],
  pathwayColors: [] as string[],
  labelGenes: [] as string[],
  knownGenes: [] as string[],
  highlightedGenes: [] as string[],
};

export type PlotDraft = typeof baseDraft;
type PlotNumericField = keyof typeof plotNumericBounds;

const numericLabels: Record<PlotNumericField, string> = {
  topN: "Number of genes", pValueCutoff: "P-value cutoff", scoreCutoff: "Score cutoff",
  widthCm: "Width (cm)", heightCm: "Height (cm)", fontSizePt: "Font size (pt)", pngDpi: "PNG resolution (dpi)",
  legendX: "Legend X (0–1)", legendY: "Legend Y (0–1)",
};

export function plotNumberInputs(draft: PlotDraft) {
  function inputs(...fields: PlotNumericField[]) {
    return fields.map(field => {
      const { min, max, integer }: { min: number; max?: number; integer?: boolean } = plotNumericBounds[field];
      return {
        field,
        label: field === "pValueCutoff" ? (draft.volcanoStatistic === "bh" ? "BH-adjusted P cutoff" : "Nominal P cutoff") : field === "topN" && draft.plotType === "gsea_lollipop" ? "Number of pathways" : numericLabels[field],
        min,
        max: max ?? (integer ? rIntegerMax : undefined),
        step: integer ? "1" : "any",
        value: draft[field],
      };
    });
  }
  const { plotType, pathwayIds } = draft;
  return {
    output: inputs("widthCm", "heightCm", "fontSizePt", "pngDpi"),
    settings: plotType === "gene_volcano" ? inputs("pValueCutoff", "scoreCutoff")
      : plotType === "gene_ranking" || plotType === "gsea_lollipop" ? inputs("topN")
      : [],
    legend: plotType === "gsea_running" && pathwayIds.length > 1 ? inputs("legendX", "legendY") : [],
  };
}

export function plotNumericIssue({ output, settings, legend }: ReturnType<typeof plotNumberInputs>) {
  for (const { label, min, max, step, value } of [...output, ...settings, ...legend]) {
    const integer = step === "1";
    if (Number.isFinite(value) && (!integer || Number.isInteger(value)) &&
        value >= min && (max === undefined || value <= max)) continue;
    const kind = integer ? "a whole number" : "a number";
    const range = max === undefined ? `of at least ${min}` : `from ${min} to ${max}`;
    return `${label} must be ${kind} ${range}.`;
  }
  return "";
}

export function createPlotDraft(section: PlotSection, saved: VisualizationResult | null): PlotDraft {
  const defaultType = plotSectionForType(defaults.plotType) === section ? defaults.plotType : plotTypesInSection(section)[0];
  const plotType = saved && plotSectionForType(saved.plotType) === section
    ? saved.plotType
    : defaultType;
  const draft = { ...baseDraft, plotType, ...plotDimensions(plotType) };
  if (saved?.plotType === "gene_volcano" && saved.parameters?.volcanoStatistic == null)
    draft.volcanoStatistic = "nominal";
  if (saved?.plotType !== plotType || !saved.parameters) return draft;

  for (const key of Object.keys(draft) as (keyof PlotDraft)[]) {
    if (key === "plotType") continue;
    const stored = saved.parameters[key];
    const fallback = draft[key];
    if (Array.isArray(fallback)) {
      const items = typeof stored === "string" ? [stored] : stored;
      if (Array.isArray(items)) {
        const values = key === "pathwayColors"
          ? items.map(item => typeof item === "string" ? item : "")
          : items.filter(item => typeof item === "string");
        Object.assign(draft, { [key]: values });
      }
    } else if ((key === "title" && typeof stored === "string") ||
        (typeof fallback === "number" && typeof stored === "number" && Number.isFinite(stored)) ||
        (typeof fallback === "string" && typeof stored === "string") ||
        (typeof fallback === "boolean" && typeof stored === "boolean")) {
      Object.assign(draft, { [key]: stored });
    }
  }
  return draft;
}

export function changePlotDirection(draft: PlotDraft, direction: string): PlotDraft {
  return {
    ...draft, direction, pathwayIds: [], pathwayColors: [], highlightedGenes: [],
    ...(draft.plotType === "gene_ranking" ? rankingColors(direction) : {}),
  };
}

export function selectPlotPathways(draft: PlotDraft, pathwayIds: string[]): PlotDraft {
  const pathwayColors = pathwayIds.map((id, index) => {
    const saved = draft.pathwayColors[draft.pathwayIds.indexOf(id)];
    return saved && /^#[0-9a-f]{6}$/i.test(saved) ? saved : pathwayCurveColor(index, draft.direction);
  });
  return { ...draft, pathwayIds, pathwayColors };
}

export function plotPathwayOptions(gsea: GseaResult | null, direction: string): PathwayHighlightOption[] {
  const key = direction === "negative" ? "negative" : "positive";
  if (gsea?.pathwayHighlights) return gsea.pathwayHighlights[key];
  const ids = new Set(gsea?.[key].map(row => String(row.ID ?? row.Description ?? "")));
  ids.delete("");
  return [...ids].map(pathwayId => ({ pathwayId, genes: [] }));
}

export function derivePlotInput(draft: PlotDraft, counts: PairedCountColumns | undefined, pathways: PathwayHighlightOption[]) {
  const columns = counts?.columns ?? [];
  const firstSelection = columns.includes(draft.condition1Column) ? draft.condition1Column : "";
  const secondSelection = columns.includes(draft.condition2Column) ? draft.condition2Column : "";
  const first = firstSelection ||
    [counts?.defaultFirst, ...columns].find(column => column && column !== secondSelection) || "";
  const second = secondSelection ||
    [counts?.defaultSecond, ...columns].find(column => column && column !== first) || "";
  const available = new Map(pathways.map(({ pathwayId, genes }) => [pathwayId, genes]));
  const defaults = selectPlotPathways(
    { ...draft, condition1Column: first, condition2Column: second },
    draft.pathwayIds.filter(id => available.has(id)),
  );
  const genes = new Set(defaults.pathwayIds.flatMap(id => available.get(id) ?? []));
  return {
    parameters: { ...defaults, highlightedGenes: draft.highlightedGenes.filter(gene => genes.has(gene)) },
    highlightOptions: [...genes],
  };
}
