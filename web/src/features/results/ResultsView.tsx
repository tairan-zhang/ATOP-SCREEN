import type { ProcessResult } from "@atop-screen/ipc-contracts";
import { DataTable, FindRowsButton } from "../../components/DataTable";
import { Icon } from "../../components/Icon";
import { ErrorBanner, Prerequisite } from "../../components/WorkspacePrimitives";
import { isPrecomputedScreen } from "../../domain/analysis-settings";
import { NcsCharts, NcsChartSelector } from "./NcsCharts";
import type { NcsView } from "./ncs/spec";

type Output = { id: string; label: string; group: string; rows?: ProcessResult["tables"]["genes"] };
type ResultProps = { analysis: ProcessResult | null; tab: string; chart: NcsView };

function outputs(analysis: ProcessResult): Output[] {
  const { tables, summary: { parameters } } = analysis;
  const items: Output[] = [
    { id: "genes", label: "Gene summary", group: "ATOP", rows: tables.genes },
    { id: "sgrna", label: "sgRNA data", group: "ATOP", rows: tables.sgrna },
    { id: "filtered", label: "Below minimum guides", group: "ATOP", rows: tables.filtered ?? [] },
  ];
  if (parameters.ncs_threshold !== undefined && parameters.ncs_enabled !== false && !isPrecomputedScreen(parameters))
    items.push({ id: "ncsCharts", label: "NCS plots", group: "Quality control" });
  if (tables.ncsQc) items.push({ id: "ncs", label: "NCS retention by gene", group: "Quality control", rows: tables.ncsQc });
  if (tables.ncsExcluded?.length) items.push({ id: "ncsExcluded", label: "Below NCS cutoff", group: "Quality control", rows: tables.ncsExcluded });
  if (tables.mageckGenes) items.push(
    { id: "mageckGenes", label: "MAGeCK genes", group: "MAGeCK RRA", rows: tables.mageckGenes },
    { id: "mageckGuides", label: "MAGeCK sgRNAs", group: "MAGeCK RRA", rows: tables.mageckGuides ?? [] },
  );
  return items;
}

export function ResultsView({ analysis, tab, chart, onTab, onChart }: ResultProps & {
  onTab: (id: string) => void; onChart: (id: NcsView) => void;
}) {
  if (!analysis) return <Prerequisite>No screen results yet.</Prerequisite>;
  const items = outputs(analysis);
  const active = items.find(item => item.id === tab) ?? items[0];
  const { mageck } = analysis.summary.parameters;
  const mageckError = mageck && typeof mageck === "object" && "status" in mageck && mageck.status === "failed" &&
    "error" in mageck && typeof mageck.error === "string" ? mageck.error : "";
  return <section className="results-table-panel">
    <header className="result-picker">
      <Icon name={active.id === "ncsCharts" ? "bar" : "table"} size={20}/>
      <select aria-label="Result table or chart" value={active.id} onChange={event => onTab(event.target.value)}>
        {Array.from(new Set(items.map(item => item.group))).map(group =>
          <optgroup key={group} label={group}>
            {items.filter(item => item.group === group).map(item =>
              <option key={item.id} value={item.id}>
                {item.label}{item.rows ? " · " + item.rows.length.toLocaleString() : ""}
              </option>)}
          </optgroup>)}
      </select>
      {active.id === "ncsCharts" && <NcsChartSelector view={chart} onChange={onChart}/>}
      {!!active.rows?.length && <FindRowsButton/>}
    </header>
    {mageckError && <ErrorBanner message={`MAGeCK RRA failed. ${mageckError}`}/>}
    {active.id === "ncsCharts" ? <div className="ncs-sheet"><NcsCharts analysis={analysis} view={chart}/></div> :
      <DataTable label={active.label} key={active.id} rows={active.rows} empty={active.id === "filtered" ? "All genes met the minimum guide count." : `No rows in ${active.label}.`}/>}
  </section>;
}
