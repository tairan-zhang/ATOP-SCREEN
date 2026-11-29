/// <reference lib="webworker" />

import { ncsChartData, type NcsChartRequest } from "./model";
import { ncsViews, type NcsView } from "./spec";
import { renderNcsSvg } from "./svg";

export type NcsChartReply =
  | { status: "ready"; charts: Map<NcsView, string> }
  | { status: "empty" }
  | { status: "error"; error: string };

const worker = self as unknown as DedicatedWorkerGlobalScope;
function reply(message: NcsChartReply) {
  worker.postMessage(message);
}

worker.onmessage = ({ data }: MessageEvent<NcsChartRequest>) => {
  try {
    const chartData = ncsChartData(data);
    if (!chartData) {
      reply({ status: "empty" });
      return;
    }
    const charts = new Map(ncsViews.map(view => [view, renderNcsSvg(chartData, view)]));
    reply({ status: "ready", charts });
  } catch (error) {
    reply({ status: "error", error: String(error) });
  }
};
