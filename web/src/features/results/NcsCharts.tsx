import { useEffect, useState } from "react";
import type { ProcessResult } from "@atop-screen/ipc-contracts";
import { SelectField } from "../../components/SelectField";
import type { NcsChartReply } from "./ncs/charts.worker";
import ChartWorker from "./ncs/charts.worker.ts?worker&inline";
import type { NcsChartRequest } from "./ncs/model";
import { isNcsView, ncsViews, ncsViewTitles, type NcsView } from "./ncs/spec";

export function NcsChartSelector({ view, onChange }: { view: NcsView; onChange: (next: NcsView) => void }) {
  return <SelectField label="NCS chart" value={view} options={ncsViews} optionLabels={ncsViewTitles}
    onChange={value => { if (isNcsView(value)) onChange(value); }}/>;
}

export function NcsCharts({ analysis, view }: { analysis: ProcessResult; view: NcsView }) {
  const [result, setResult] = useState<NcsChartReply | null>(null);
  useEffect(() => {
    setResult(null);
    const worker = new ChartWorker();
    worker.onmessage = ({ data }: MessageEvent<NcsChartReply>) => setResult(data);
    worker.onerror = event => setResult({ status: "error", error: event.message || "Could not draw NCS charts." });
    const { sgrna, ncsExcluded } = analysis.tables;
    const request: NcsChartRequest = { tables: { sgrna, ncsExcluded }, parameters: analysis.summary.parameters };
    worker.postMessage(request);
    return () => worker.terminate();
  }, [analysis]);

  const svg = result?.status === "ready" ? result.charts.get(view) : undefined;
  return <section>
    {result?.status === "error" ? <p role="alert">{result.error}</p> :
      result?.status === "empty" ? <p role="status">NCS data are unavailable for this run.</p> :
      svg ? <img className="ncs-chart" alt={ncsViewTitles[view]} src={"data:image/svg+xml;charset=UTF-8," + encodeURIComponent(svg)}/> :
      <p role="status">Preparing NCS plots…</p>}
  </section>;
}
