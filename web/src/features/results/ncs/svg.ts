import { visualizationPalette } from "../../../domain/analysis-settings";
import type { NcsChartData } from "./model";
import { ncsBinIndex, ncsBins, ncsComponents, ncsComponentTitles, ncsViewTitles, type NcsView } from "./spec";

const width = 900;
const height = 590;
const left = 104;
const right = width - 35;
const top = 82;
const bottom = height - 83;
const plotWidth = right - left;
const plotHeight = bottom - top;
const fontSize = 14;
const cutoffLabel = "NCS cutoff";
const { enrichment, depletion, lightEnrichment, lightDepletion } = visualizationPalette;

const entities = { "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" };
type Point = readonly [x: number, y: number | null];

function escape(value: string | null) {
  return (value ?? "").replace(/[&<>"']/g, character => entities[character as keyof typeof entities]);
}

function formatNumber(value: number) {
  return Number(value.toFixed(3)).toString();
}

function text(x: number, y: number, label: string, size = fontSize, anchor = "start", color = "#1d1d1f") {
  return `<text x="${x}" y="${y}" font-size="${size}" text-anchor="${anchor}" fill="${color}">${escape(label)}</text>`;
}

function line(x1: number, y1: number, x2: number, y2: number, color = "#666", dash?: string) {
  return `<line x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}" stroke="${color}" stroke-width="1.5" ${dash ? `stroke-dasharray="${dash}"` : ""}/>`;
}

const x = (value: number, max = 1) => left + value / max * plotWidth;
const y = (value: number, max = 1) => top + plotHeight - value / max * plotHeight;

function verticalLabel(label: string) {
  return `<text transform="translate(16 ${top + plotHeight / 2}) rotate(-90)" font-size="${fontSize}" text-anchor="middle">${escape(label)}</text>`;
}

function axes(xMax: number, yMax: number, xLabel: string, yLabel: string) {
  let content = line(left, top, left, bottom) + line(left, bottom, right, bottom);
  for (let index = 0; index <= 5; index++) {
    const xValue = index * xMax / 5;
    const yValue = index * yMax / 5;
    const tickX = x(xValue, xMax);
    const tickY = y(yValue, yMax);
    content += line(tickX, bottom, tickX, bottom + 5) + text(tickX, bottom + 24, formatNumber(xValue), fontSize, "middle");
    content += line(left - 5, tickY, left, tickY) + text(left - 12, tickY + 5, formatNumber(yValue), fontSize, "end");
  }
  return content + text(left + plotWidth / 2, height - 22, xLabel, fontSize, "middle") + verticalLabel(yLabel);
}

function path(points: Point[], xMax: number, yMax: number, color = depletion) {
  let data = "";
  let connected = false;
  for (const [xValue, yValue] of points) {
    if (yValue === null || !Number.isFinite(yValue)) {
      connected = false;
      continue;
    }
    data += `${connected ? "L" : "M"}${x(xValue, xMax).toFixed(2)},${y(yValue, yMax).toFixed(2)} `;
    connected = true;
  }
  return `<path d="${data}" fill="none" stroke="${color}" stroke-width="2.4"/>`;
}

function densityChart({ density, params: { threshold }, median, q10 }: NcsChartData) {
  const yMax = Math.max(...density.map(point => point[1]), 1) * 1.1;
  const area = `M${left},${bottom} ` + density.map(([xValue, yValue]) => `L${x(xValue)},${y(yValue, yMax)}`).join(" ") + ` L${x(1)},${bottom} Z`;
  return axes(1, yMax, "NCS", "Density")
    + `<path d="${area}" fill="${lightDepletion}"/>`
    + `<rect x="${left}" y="${top}" width="${plotWidth * threshold}" height="${plotHeight}" fill="${enrichment}" opacity=".10"/>`
    + path(density, 1, yMax) + line(x(threshold), top, x(threshold), bottom, enrichment)
    + text(right - 12, top + 25, `Median: ${formatNumber(median)} · P10: ${formatNumber(q10)}`, fontSize, "end");
}

function removalChart({ curve, params: { threshold }, total, removedPercent }: NcsChartData) {
  return axes(1, 100, cutoffLabel, "sgRNAs removed (%)")
    + path(curve.map(point => [point.threshold, point.removed / total * 100]), 1, 100)
    + line(x(threshold), top, x(threshold), bottom, enrichment)
    + `<circle cx="${x(threshold)}" cy="${y(removedPercent, 100)}" r="6" fill="white" stroke="${enrichment}" stroke-width="2"/>`;
}

function scatterChart({ scatter, params: { threshold } }: NcsChartData) {
  const xMax = Math.max(...scatter.map(point => point[0]), 0.1) * 1.03;
  const clip = `<defs><clipPath id="ncs-plot-clip"><rect x="${left}" y="${top}" width="${plotWidth}" height="${plotHeight}"/></clipPath></defs>`;
  const field = `<rect x="${left}" y="${y(threshold)}" width="${plotWidth}" height="${plotHeight * threshold}" fill="${lightEnrichment}" opacity=".55"/>`;
  const points = scatter.map(([effect, score, guide, gene], index) => {
    const label = `${escape(gene)} · ${escape(guide)} · NCS ${formatNumber(score)}`;
    return `<circle data-ncs-point="${index}" tabindex="0" role="button" aria-label="${label}" cx="${x(effect, xMax).toFixed(2)}" cy="${y(score).toFixed(2)}" r="1.8" fill="#96989D" opacity=".45"/>`;
  }).join("");
  const trend = Array.from({ length: 20 }, (_, index): Point => {
    const bin = scatter.filter(([effect]) => effect >= index * xMax / 20 && effect < (index + 1) * xMax / 20);
    return [(index + 0.5) * xMax / 20, bin.length >= 5 ? bin.reduce((sum, point) => sum + point[1], 0) / bin.length : null];
  });
  return axes(xMax, 1, "|mean LFC|", "NCS") + clip
    + `<g clip-path="url(#ncs-plot-clip)">${field}${points}</g>`
    + line(left, y(threshold), right, y(threshold), enrichment)
    + path(trend, xMax, 1)
    + text(right - 12, top + 22, `Points shown: ${scatter.length} · Binned mean trend`, fontSize - 2, "end");
}

function componentsChart({ boxes, params: { threshold } }: NcsChartData) {
  const cutoffBinIndex = ncsBinIndex(threshold);
  const cutoffBin = ncsBins[cutoffBinIndex];
  const fraction = cutoffBinIndex + (threshold - cutoffBin.minimum) / (cutoffBin.maximum - cutoffBin.minimum);
  const panels = ncsComponents.map((component, index) => {
    const panelLeft = left + index * plotWidth / ncsComponents.length;
    const panelWidth = plotWidth / ncsComponents.length - 24;
    let content = text(panelLeft + panelWidth / 2, top - 12, ncsComponentTitles[component], fontSize, "middle")
      + line(panelLeft, top, panelLeft, bottom) + line(panelLeft, bottom, panelLeft + panelWidth, bottom);
    for (let tick = 0; tick <= 4; tick++) {
      content += text(panelLeft - 6, y(tick / 4) + 4, formatNumber(tick / 4), fontSize - 3, "end");
    }
    for (const { bin, stats } of boxes.filter(box => box.component === component)) {
      const binCenter = panelLeft + (bin + 0.5) * panelWidth / ncsBins.length;
      const boxWidth = panelWidth / ncsBins.length * 0.55;
      const definition = ncsBins[bin];
      content += `<text transform="translate(${binCenter},${bottom + 15}) rotate(-35)" font-size="${fontSize - 3}" text-anchor="end">${escape(definition.label)}</text>`;
      if (!stats) continue;
      const [min, lower, median, upper, max] = stats;
      const removed = definition.maximum <= threshold;
      const color = removed ? enrichment : depletion;
      const fill = removed ? lightEnrichment : lightDepletion;
      content += line(binCenter, y(min), binCenter, y(max), color)
        + `<rect x="${binCenter - boxWidth / 2}" y="${y(upper)}" width="${boxWidth}" height="${Math.max(1, (upper - lower) * plotHeight)}" fill="${fill}" stroke="${color}"/>`
        + line(binCenter - boxWidth / 2, y(median), binCenter + boxWidth / 2, y(median), color);
    }
    const cutoffX = panelLeft + fraction * panelWidth / ncsBins.length;
    return content + line(cutoffX, top, cutoffX, bottom, enrichment, "4 5");
  });
  return panels.join("")
    + text(left + plotWidth / 2, height - 9, "NCS bin · whiskers show min–max", fontSize, "middle")
    + verticalLabel("Component score");
}

function signalChart({ curve, params: { threshold, topN } }: NcsChartData) {
  const yMax = Math.max(120, ...curve.flatMap(point => [point.positive ?? 0, point.negative ?? 0])) * 1.06;
  return axes(1, yMax, cutoffLabel, "Score magnitude / unfiltered baseline (%)")
    + line(left, y(100, yMax), right, y(100, yMax), "#999", "3 5")
    + path(curve.map(point => [point.threshold, point.positive]), 1, yMax, enrichment)
    + path(curve.map(point => [point.threshold, point.negative]), 1, yMax, depletion)
    + line(x(threshold), top, x(threshold), bottom, "#999", "4 4")
    + text(right - 12, top + 20, `Positive · Top ${topN}`, fontSize - 1, "end", enrichment)
    + text(right - 12, top + 41, `Negative · Top ${topN}`, fontSize - 1, "end", depletion);
}

const chart = {
  density: densityChart,
  removal: removalChart,
  scatter: scatterChart,
  components: componentsChart,
  signal: signalChart,
} satisfies Record<NcsView, (data: NcsChartData) => string>;

export function renderNcsSvg(data: NcsChartData, view: NcsView) {
  const title = ncsViewTitles[view];
  const summary = `${cutoffLabel}: ${formatNumber(data.params.threshold)} · Removed: ${data.removed} / ${data.total} (${data.removedPercent.toFixed(1)}%)`;
  const content = text(left, 32, title, fontSize + 5) + text(left, 57, summary, fontSize - 1) + chart[view](data);
  return `<svg xmlns="http://www.w3.org/2000/svg" width="${width}" height="${height}" viewBox="0 0 ${width} ${height}" role="img" aria-label="${escape(title)}"><rect x="-900" y="-590" width="2700" height="1770" fill="white"/><g font-family="Arial, sans-serif" fill="#1d1d1f">${content}</g></svg>`;
}
