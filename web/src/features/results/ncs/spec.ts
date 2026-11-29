export const ncsViewTitles = {
  density: "NCS distribution",
  removal: "sgRNA removal by threshold",
  scatter: "NCS and effect size",
  components: "Components by NCS bin",
  signal: "Gene score sensitivity",
} as const;

export type NcsView = keyof typeof ncsViewTitles;
export const ncsViews = Object.keys(ncsViewTitles) as NcsView[];
export const defaultNcsView: NcsView = "density";

export function isNcsView(value: string): value is NcsView {
  return Object.hasOwn(ncsViewTitles, value);
}

export const ncsComponentTitles = { dir: "Direction", mag: "Magnitude", stab: "Stability" } as const;
export type NcsComponent = keyof typeof ncsComponentTitles;
export const ncsComponents = Object.keys(ncsComponentTitles) as NcsComponent[];

const edges = [0, 0.05, 0.1, 0.2, 0.4, 1];
export const ncsBins = edges.slice(1).map((maximum, index) => {
  const minimum = edges[index];
  const minLabel = minimum.toFixed(2);
  const maxLabel = maximum.toFixed(2);
  const label = minimum === 0 ? `<${maxLabel}` : maximum === 1 ? `≥${minLabel}` : `${minLabel}–${maxLabel}`;
  return { minimum, maximum, label };
});

// Scores have already been validated to lie in [0, 1]. Only the last bin includes its upper bound.
export function ncsBinIndex(score: number) {
  return score === 1 ? ncsBins.length - 1 : ncsBins.findIndex(({ maximum }) => score < maximum);
}
