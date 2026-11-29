import defaults from "../../../packages/analysis-engine/inst/worker/request-defaults.json";

export const screenDefaults = defaults.screen;
export const gseaDefaults = defaults.gsea;

export function readSavedInputChecksum(value: unknown) {
  return typeof value === "string" && /^[0-9a-f]{64}$/.test(value) ? value : undefined;
}

export function isPrecomputedScreen(parameters?: Record<string, unknown>) {
  const skipNormalization = parameters?.skip_normalization;
  return skipNormalization == null ? parameters?.comparison_mode === "precomputed" : skipNormalization === true;
}

export const rIntegerMax = 2147483647;

export function isRInteger(value: number, minimum: number) {
  return Number.isInteger(value) && value >= minimum && value <= rIntegerMax;
}

const plots = defaults.visualization;
export const visualizationPalette = plots.palette;
export const plotNumericBounds = plots.numericBounds;
const sections = plots.plotSections;
export type PlotSection = keyof typeof sections;

const plotTypes = new Map(Object.entries(sections).flatMap(([section, definitions]) =>
  Object.entries(definitions).map(([type, dimensions]) => [type, { section: section as PlotSection, dimensions }] as const)));

export function plotTypesInSection(section: PlotSection) {
  return Object.keys(sections[section]);
}

export function plotSectionForType(plotType: string) {
  return plotTypes.get(plotType)?.section;
}

function paletteColor(role: string) {
  if (!Object.hasOwn(visualizationPalette, role)) throw new Error(`Unknown visualization color role: ${role}`);
  return visualizationPalette[role as keyof typeof visualizationPalette];
}

function resolveColors<Fields extends string>(roles: Record<Fields, string>) {
  const colors = {} as Record<Fields, string>;
  for (const field in roles) colors[field] = paletteColor(roles[field]);
  return colors;
}

export function rankingColors(direction: string) {
  return resolveColors(direction === "negative" ? plots.rankingColors.negative : plots.rankingColors.positive);
}

export function plotDimensions(plotType: string) {
  return plotTypes.get(plotType)?.dimensions ?? sections.pathway.gsea_running;
}

export const visualizationDefaults = {
  ...plots.parameters,
  ...resolveColors(plots.colors),
  ...rankingColors(plots.parameters.direction),
  ...plotDimensions(plots.parameters.plotType),
};

const curvePalette = plots.curvePalette.map(paletteColor);
export function pathwayCurveColor(index: number, direction = "positive") {
  const slot = index % curvePalette.length;
  if (direction === "negative" && slot < 2) {
    return slot === 0 ? visualizationPalette.depletion : visualizationPalette.enrichment;
  }
  return curvePalette[slot];
}
