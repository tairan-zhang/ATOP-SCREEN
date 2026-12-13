import type { FileInspection } from "@atop-screen/ipc-contracts";
import { isPrecomputedScreen, isRInteger, rIntegerMax, readSavedInputChecksum, screenDefaults } from "../../domain/analysis-settings";
import { readSavedSampleColumns } from "../../domain/sample-columns";
import { inferMatrixColumnMapping } from "./columnMapping";

export const comparisonModeLabels = {
  auto: "Automatic", paired: "Matched pairs", shared_baseline: "Shared baseline", group_means: "Ratio of group means",
};

export function sampleFields(columns: string[]) {
  const mapping = inferMatrixColumnMapping([...new Set(columns)]);
  return {
    gRNA_col: mapping.gRNA,
    gene_col: mapping.gene,
    sequence_col: mapping.sequence,
    condition1_replicate_cols: mapping.treatment,
    condition2_replicate_cols: mapping.control,
  };
}

const editableDefaults = {
  comparison_mode: screenDefaults.comparison_mode,
  skip_normalization: screenDefaults.skip_normalization,
  diff_score_col1: screenDefaults.diff_score_col1 ?? "",
  diff_score_col2: screenDefaults.diff_score_col2 ?? "",
  permutation_seed: screenDefaults.permutation_seed,
  N_perm: screenDefaults.N_perm,
  pseudo_count_lfc: screenDefaults.pseudo_count_lfc,
  min_sgrna_threshold: screenDefaults.min_sgrna_threshold,
  user_engine_choice: screenDefaults.user_engine_choice,
  ncs_delta0: screenDefaults.ncs_delta0,
  ncs_delta1: screenDefaults.ncs_delta1,
  ncs_delta2: screenDefaults.ncs_delta2,
  ncs_threshold: screenDefaults.ncs_threshold,
};

export type AnalysisValues = typeof editableDefaults & ReturnType<typeof sampleFields>;

export type ScreenDraft = {
  path: string;
  expectedInputSha256?: string;
  inspection: FileInspection | null;
  values: AnalysisValues;
  withMageck: boolean;
  analysisName: string;
};

type StoredScreenSettings = { config: Record<string, unknown> | null; parameters?: Record<string, unknown> };

export function createScreenDraft(path: string, inspection: FileInspection | null, { config, parameters }: StoredScreenSettings): ScreenDraft {
  const saved = config ?? parameters;
  const values = initialAnalysisValues(inspection?.columns ?? [], saved, parameters);
  return {
    path,
    expectedInputSha256: path ? readSavedInputChecksum(parameters?.input_sha256) : undefined,
    inspection,
    values,
    withMageck: !values.skip_normalization && saved?.run_mageck === true,
    analysisName: "",
  };
}

export function applyInspectedMatrix(draft: ScreenDraft, path: string, inspection: FileInspection): ScreenDraft {
  const values = { ...draft.values, ...sampleFields(inspection.columns) };
  for (const field of ["diff_score_col1", "diff_score_col2"] as const) {
    if (!inspection.columns.includes(values[field])) values[field] = "";
  }
  return { ...draft, path, expectedInputSha256: undefined, inspection, values };
}

export function initialAnalysisValues(columns: string[], saved?: Record<string, unknown>, parameters = saved): AnalysisValues {
  const values = { ...editableDefaults, ...sampleFields(columns) };
  if (!saved) return values;

  for (const key of Object.keys(editableDefaults)) {
    const field = key as keyof typeof editableDefaults;
    const value = saved[field] ?? parameters?.[field];
    const validNumber = typeof values[field] === "number" && typeof value === "number" && Number.isFinite(value);
    const validText = typeof values[field] === "string" && typeof value === "string";
    if (validNumber || validText) {
      Object.assign(values, { [field]: value });
    }
  }
  // A resolved mode in an older result still describes how its scores were computed.
  const design = typeof parameters?.comparison_mode === "string" ? parameters : saved;
  values.skip_normalization = isPrecomputedScreen(parameters?.skip_normalization == null ? design : parameters);
  const requested = parameters?.comparison_mode_requested ?? design.comparison_mode_requested;
  const mode = typeof requested === "string" && Object.hasOwn(comparisonModeLabels, requested) ? requested : design.comparison_mode;
  values.comparison_mode = typeof mode === "string" && Object.hasOwn(comparisonModeLabels, mode) ? mode : screenDefaults.comparison_mode;
  for (const field of ["gRNA_col", "gene_col", "sequence_col"] as const) {
    const value = saved[field] ?? parameters?.[field];
    if (typeof value === "string") values[field] = value;
    if (field === "sequence_col" && value === null) values[field] = "";
  }
  for (const field of ["condition1_replicate_cols", "condition2_replicate_cols"] as const) {
    values[field] = readSavedSampleColumns(saved[field], columns) ?? values[field];
  }
  return values;
}

export function screenSettingsIssue(values: AnalysisValues, ncsEnabled: boolean) {
  if (!isRInteger(values.permutation_seed, 0)) return `Enter a whole-number permutation seed from 0 to ${rIntegerMax}.`;
  if (!isRInteger(values.N_perm, 0)) return `Enter a whole-number permutation count from 0 to ${rIntegerMax}.`;
  if (!isRInteger(values.min_sgrna_threshold, 0)) return `Enter a whole-number minimum sgRNA count from 0 to ${rIntegerMax}.`;
  if (!Number.isFinite(values.pseudo_count_lfc) || values.pseudo_count_lfc < 0) return "Enter a nonnegative LFC pseudo-count.";
  if (ncsEnabled) {
    const { ncs_threshold, ncs_delta0, ncs_delta1, ncs_delta2 } = values;
    if (!Number.isFinite(ncs_threshold) || ncs_threshold < 0 || ncs_threshold > 1) return "Enter an NCS cutoff between 0 and 1.";
    if (!Number.isFinite(ncs_delta0) || ncs_delta0 < 0) return "Enter a nonnegative NCS direction dead zone.";
    if (!Number.isFinite(ncs_delta1) || ncs_delta1 <= 0) return "Enter a positive NCS magnitude scale.";
    if (!Number.isFinite(ncs_delta2) || ncs_delta2 <= 0) return "Enter a positive NCS stability scale.";
  }
  return "";
}

export function describeScreenDesign(values: AnalysisValues, columns: string[]) {
  const { gRNA_col, gene_col, sequence_col, condition1_replicate_cols: endpoints,
    condition2_replicate_cols: baselines, comparison_mode, skip_normalization,
    diff_score_col1, diff_score_col2 } = values;
  const identifiers = [gRNA_col, gene_col, sequence_col].filter(Boolean);
  const headers = new Set(columns);
  const identifierOptions = [...headers];
  const countColumns = identifierOptions.filter(column => !identifiers.includes(column));
  const measurements = skip_normalization ? [diff_score_col1, diff_score_col2] : [...endpoints, ...baselines];
  const equalSize = endpoints.length === baselines.length;
  const oneBaseline = baselines.length === 1;
  const inferred = equalSize ? "paired" : oneBaseline ? "shared_baseline" : "group_means";
  const mode = skip_normalization ? "precomputed" : comparison_mode === "auto" ? inferred : comparison_mode;
  const overlap = endpoints.some((column) => baselines.includes(column));
  const pairingWarning = overlap ? "A column is used in both groups."
    : equalSize ? "" : "Matched pairs need equal numbers of endpoints and baselines.";

  let error = "";
  if (!gRNA_col || !gene_col || !headers.has(gRNA_col) || !headers.has(gene_col)) {
    error = "Inspect the screen matrix and select its sgRNA and gene columns first.";
  } else if (sequence_col && !headers.has(sequence_col)) {
    error = "The selected sequence column is not present in the input data.";
  } else if (new Set(identifiers).size !== identifiers.length) {
    error = "Select different columns for guide, gene and sequence identifiers.";
  } else if (skip_normalization && measurements.some(column => !column || !headers.has(column))) {
    error = "Select both differential-score columns from the inspected matrix.";
  } else if (!skip_normalization && (!endpoints.length || !baselines.length ||
      measurements.some(column => !headers.has(column)))) {
    error = "Select at least one treatment and one control column from the inspected matrix.";
  } else if (measurements.some(column => identifiers.includes(column))) {
    error = "Identifier columns cannot be used as measurements.";
  } else if (!skip_normalization && (new Set(endpoints).size !== endpoints.length || new Set(baselines).size !== baselines.length)) {
    error = "A sample group cannot contain the same count column twice.";
  } else if (!skip_normalization && overlap) {
    error = "Treatment and control selections cannot contain the same count column.";
  } else if (mode === "paired" && !equalSize) {
    error = "Paired LFC requires equally sized groups.";
  } else if (mode === "shared_baseline" && !oneBaseline) {
    error = "Shared baseline requires one baseline sample.";
  } else if (headers.size !== columns.length) {
    const selected = new Set([...identifiers, ...measurements]);
    const ambiguous = [...selected].filter(name => columns.indexOf(name) !== columns.lastIndexOf(name));
    if (ambiguous.length) error = `Selected column names must be unique in the matrix: ${ambiguous.join(", ")}.`;
  }
  const ncsEnabled = mode === "paired" || mode === "shared_baseline";
  return { identifierOptions, countColumns, mode, ncsEnabled, pairingWarning, error };
}
