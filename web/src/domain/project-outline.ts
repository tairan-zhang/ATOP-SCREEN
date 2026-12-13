import type { Project, ProjectAnalysis, ProjectGseaRun } from "@atop-screen/ipc-contracts";
import { runTitle } from "./run-labels";

type Entry = {
  key: string;
  parent?: string;
  project: Project;
  analysis?: ProjectAnalysis;
  run?: ProjectGseaRun;
  title: string;
  date: string;
  expanded?: boolean;
};

const dateFormat = new Intl.DateTimeFormat(undefined, { dateStyle: "medium", timeStyle: "short" });
function displayDate(value: string | null) {
  const time = Date.parse(value || "");
  return Number.isFinite(time) ? dateFormat.format(time) : "";
}

export function projectOutline(projects: Project[], expansion: ReadonlyMap<string, boolean>, currentId: string) {
  const rows: Entry[] = [];
  for (const project of projects) {
    const key = JSON.stringify([project.id]);
    const analyses = project.analyses ?? [];
    const expanded = analyses.length ? expansion.get(key) ?? (project.id === currentId || projects.length === 1) : undefined;
    rows.push({ key, title: project.name, project, date: displayDate(project.updatedAt), expanded });
    if (!expanded) continue;
    for (const analysis of analyses) {
      const id = JSON.stringify([project.id, analysis.id]);
      const open = analysis.gseaRuns.length ? expansion.get(id) ?? analyses.length === 1 : undefined;
      const title = analysis.name === project.name && analysis.runNumber ? `ATOP ${analysis.runNumber}` : runTitle(analysis);
      rows.push({ key: id, parent: key, title, project, analysis, date: displayDate(analysis.completedAt), expanded: open });
      if (!open) continue;
      for (const run of analysis.gseaRuns) {
        rows.push({ key: JSON.stringify([project.id, analysis.id, run.id]), parent: id,
          title: runTitle(run), project, analysis, run, date: displayDate(run.completedAt) });
      }
    }
  }
  return rows;
}
