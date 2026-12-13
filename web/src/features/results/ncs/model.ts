import type { ProcessResult } from "@atop-screen/ipc-contracts";
import { isRInteger, screenDefaults } from "../../../domain/analysis-settings";
import { ncsBinIndex, ncsBins, ncsComponents } from "./spec";

const topN = 50;
const ascending = (a: number, b: number) => a - b;

type ChartGuide = {
  gene: string | null;
  guide: string | null;
  effect: number | null;
  ncs: number | null;
  dir: number | null;
  mag: number | null;
  stab: number | null;
};
type PlottedGuide = ChartGuide & { effect: number; ncs: number };
type GeneGuide = { effect: number; ncs: number | null };
type TopNRatio = { numerator: number; denominator: number };
export type NcsChartRequest = {
  tables: Pick<ProcessResult["tables"], "sgrna" | "ncsExcluded">;
  parameters: ProcessResult["summary"]["parameters"];
};

function finite(value: unknown): number | null {
  return typeof value === "number" && Number.isFinite(value) ? value : null;
}

function score(value: unknown): number | null {
  const number = finite(value);
  return number !== null && number >= 0 && number <= 1 ? number : null;
}

function identifier(value: unknown): string | null {
  return typeof value === "string" || finite(value) !== null ? String(value) : null;
}

function savedTopNRatio(value: unknown): TopNRatio {
  if (value && typeof value === "object" && "numerator" in value && "denominator" in value) {
    const { numerator, denominator } = value;
    if (typeof numerator === "number" && typeof denominator === "number"
        && isRInteger(numerator, 1) && isRInteger(denominator, numerator)) {
      return { numerator, denominator };
    }
  }
  // Legacy results predate the exact ratio. Their decimal fraction may be rounded.
  return { numerator: 2, denominator: 3 };
}

function quantile(sorted: number[], probability: number) {
  const index = (sorted.length - 1) * probability;
  const lower = Math.floor(index);
  return sorted[lower] + (sorted[Math.ceil(index)] - sorted[lower]) * (index - lower);
}

function countBelow(sorted: number[], cutoff: number) {
  let lower = 0;
  let upper = sorted.length;
  while (lower < upper) {
    const middle = Math.floor((lower + upper) / 2);
    if (sorted[middle] < cutoff) lower = middle + 1;
    else upper = middle;
  }
  return lower;
}

function estimateDensity(scores: number[]) {
  const histogram = Array<number>(256).fill(0);
  for (const value of scores) histogram[Math.min(255, Math.floor(value * 256))]++;

  // Smooth a fixed grid for display. The removal curve uses the exact scores.
  const bandwidth = 0.02;
  return histogram.map((_, index) => {
    const x = index / 255;
    const density = histogram.reduce((sum, count, bin) => {
      const distance = (x - (bin + 0.5) / 256) / bandwidth;
      return Math.abs(distance) < 5 ? sum + count * Math.exp(-0.5 * distance * distance) : sum;
    }, 0);
    return [x, density / (scores.length * bandwidth * Math.sqrt(2 * Math.PI))] as const;
  });
}

function componentBoxes(rows: ChartGuide[]) {
  const groups = ncsBins.map((): ChartGuide[] => []);
  for (const row of rows) {
    if (row.ncs !== null) groups[ncsBinIndex(row.ncs)].push(row);
  }
  return groups.flatMap((guides, bin) => {
    return ncsComponents.map(component => {
      const values = guides.flatMap(row => row[component] ?? []).sort(ascending);
      const stats = values.length
        ? [values[0], quantile(values, 0.25), quantile(values, 0.5), quantile(values, 0.75), values[values.length - 1]] as const
        : null;
      return { bin, component, stats };
    });
  });
}

function prepareGeneGuides(rows: ChartGuide[], minGuides: number) {
  const genes = new Map<string, GeneGuide[]>();
  for (const { gene, effect, ncs } of rows) {
    if (gene === null || effect === null) continue;
    const guides = genes.get(gene);
    if (guides) guides.push({ effect, ncs });
    else genes.set(gene, [{ effect, ncs }]);
  }
  return [...genes.values()]
    .filter(guides => guides.length >= minGuides)
    .map(guides => guides.sort((a, b) => a.effect - b.effect));
}

function geneSignal(genes: GeneGuide[][], cutoff: number, minGuides: number, { numerator, denominator }: TopNRatio) {
  const positive: number[] = [];
  const negative: number[] = [];
  for (const guides of genes) {
    // Filtering keeps effect order and retains guides whose NCS is unavailable.
    const retained = guides.filter(({ ncs }) => ncs === null || ncs >= cutoff);
    if (retained.length < minGuides) continue;
    const count = Math.ceil(numerator * retained.length / denominator);
    let upper = 0;
    let lower = 0;
    for (let index = 0; index < count; index++) {
      upper += retained[retained.length - count + index].effect;
      lower += retained[index].effect;
    }
    positive.push(upper / count);
    negative.push(lower / count);
  }
  if (!positive.length) return { positive: null, negative: null };
  return {
    positive: quantile(positive.sort(ascending).slice(-topN), 0.5),
    negative: quantile(negative.sort(ascending).slice(0, topN), 0.5),
  };
}

function relativeSignal(value: number | null, baseline: number | null) {
  return value === null || baseline === null || Math.abs(baseline) < 1e-12
    ? null : Math.abs(value) / Math.abs(baseline) * 100;
}

export function ncsChartData({ tables, parameters }: NcsChartRequest) {
  const threshold = score(parameters.ncs_threshold);
  if (threshold === null) return null;
  const geneColumn = typeof parameters.gene_col === "string" ? parameters.gene_col : screenDefaults.gene_col;
  const guideColumn = typeof parameters.gRNA_col === "string" ? parameters.gRNA_col : screenDefaults.gRNA_col;
  const recordedMinimum = finite(parameters.min_sgrna_threshold);
  const minimum = recordedMinimum !== null && Number.isInteger(recordedMinimum) && recordedMinimum >= 0
    ? recordedMinimum : screenDefaults.min_sgrna_threshold;
  const minGuides = Math.max(1, minimum);
  const rows = [...tables.sgrna, ...(tables.ncsExcluded ?? [])].map(row => ({
    gene: identifier(row[geneColumn]), guide: identifier(row[guideColumn]),
    effect: finite(row.diff_score), ncs: score(row.NCS),
    dir: score(row.dir_score), mag: score(row.mag_score), stab: score(row.stab_score),
  }));
  const scores = rows.flatMap(row => row.ncs ?? []).sort(ascending);
  if (!scores.length) return null;

  const topNRatio = savedTopNRatio(parameters.top_n_ratio);
  const genes = prepareGeneGuides(rows, minGuides);
  const baseline = geneSignal(genes, 0, minGuides, topNRatio);
  const curve = Array.from({ length: 41 }, (_, index) => {
    const cutoff = index / 40;
    const signal = index === 0 ? baseline : geneSignal(genes, cutoff, minGuides, topNRatio);
    return {
      threshold: cutoff, removed: countBelow(scores, cutoff),
      positive: relativeSignal(signal.positive, baseline.positive),
      negative: relativeSignal(signal.negative, baseline.negative),
    };
  });
  const plottedGuides = rows.filter((row): row is PlottedGuide => row.effect !== null && row.ncs !== null);
  const step = Math.max(1, Math.ceil(plottedGuides.length / 4000));
  const scatter = plottedGuides.filter((_, index) => index % step === 0)
    .map(row => [Math.abs(row.effect), row.ncs, row.guide, row.gene] as const);
  const removed = countBelow(scores, threshold);
  return {
    params: { threshold, topN }, total: rows.length, removed, removedPercent: 100 * removed / rows.length,
    median: quantile(scores, 0.5), q10: quantile(scores, 0.1),
    density: estimateDensity(scores), boxes: componentBoxes(rows), curve, scatter,
  };
}

export type NcsChartData = NonNullable<ReturnType<typeof ncsChartData>>;
