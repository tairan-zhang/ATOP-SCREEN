import type { ProjectAnalysis, ProjectGseaRun } from "@atop-screen/ipc-contracts";

export function runTitle(run: ProjectAnalysis | ProjectGseaRun) {
  const kind = "gseaRuns" in run ? "ATOP" : "GSEA";
  return [run.runNumber && `${kind} ${run.runNumber}`, run.name].filter(Boolean).join(" · ");
}

const dateTime = new Intl.DateTimeFormat(undefined, { dateStyle: "medium", timeStyle: "short" });

export function runDetail(run: ProjectAnalysis | ProjectGseaRun) {
  const count = "gseaRuns" in run ? run.geneRows : run.pathwayRows;
  const date = Date.parse(run.completedAt || "");
  return [
    count != null && `${count.toLocaleString()} ${count === 1 ? "row" : "rows"}`,
    Number.isFinite(date) && dateTime.format(date),
  ].filter(Boolean).join(" · ");
}
