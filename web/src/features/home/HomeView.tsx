import type { Project, View } from "@atop-screen/ipc-contracts";
import { runTitle, runDetail } from "../../domain/run-labels";
import { Icon } from "../../components/Icon";

type HomeProps = {
  project: Project;
  analysisReady: boolean;
  onNavigate: (view: View) => void;
  onOpen: (id: string, gseaId?: string) => void;
};

const actions = [
  { view: "analysis", icon: "flask", label: "Analyze Counts" },
  { view: "gsea", icon: "network", label: "Enrich Pathways" },
  { view: "visualize", icon: "scatter", label: "Plot Results" },
] as const;

export function HomeView({ project, analysisReady, onNavigate, onOpen }: HomeProps) {
  const analyses = project.analyses ?? [];
  return <div className="home-view">
    <header className="home-project">
      <Icon name="folder" size={52}/>
      <div>
        <h2 className="project-heading">{project.name}</h2>
        <p>{project.workspacePath}</p>
      </div>
    </header>
    <section>
      <h3>Project Actions</h3>
      <div className="project-list">
        {actions.map(action => <button key={action.view} type="button"
          disabled={!analysisReady && action.view !== "analysis"} onClick={() => onNavigate(action.view)}>
          <Icon name={action.icon} size={19}/><span>{action.label}</span><Icon name="chevronRight"/>
        </button>)}
      </div>
      {!analysisReady && <p className="muted">Pathways and plots are available after analysis.</p>}
    </section>
    <section>
      <h3>Saved Analyses</h3>
      {analyses.length ? <div className="project-list">
        {analyses.map(entry => <div key={entry.id} className="home-analysis">
          <button type="button" onClick={() => onOpen(entry.id)}>
            <Icon name="table" size={19}/>
            <span>{runTitle(entry)}<small>{runDetail(entry)}</small></span>
            <Icon name="chevronRight"/>
          </button>
          {entry.gseaRuns.length > 0 && <details>
            <summary>{entry.gseaRuns.length} GSEA {entry.gseaRuns.length === 1 ? "run" : "runs"}</summary>
            {entry.gseaRuns.map(run => <button key={run.id} type="button" onClick={() => onOpen(entry.id, run.id)}>
              <Icon name="bar"/><span>{runTitle(run)}<small>{runDetail(run)}</small></span><Icon name="chevronRight"/>
            </button>)}
          </details>}
        </div>)}
      </div> : <p className="muted">No saved analyses.</p>}
    </section>
  </div>;
}
