import { Button } from "../../vendor/beui/components/motion/button/base";
import { CenterMorphModal, CenterMorphModalContent } from "../../vendor/beui/components/motion/center-morph-modal";
import { useState } from "react";
import type { Project } from "@atop-screen/ipc-contracts";
import { fileName } from "../domain/format";
import { Icon } from "./Icon";
import { ErrorBanner } from "./WorkspacePrimitives";

function formatDate(value: string) {
  const date = new Date(value);
  if (Number.isNaN(date.getTime())) return "—";
  return new Intl.DateTimeFormat(undefined, { dateStyle: "medium", timeStyle: "short" }).format(date);
}

type Removal = { id: string; phase: "confirm" | "removing" } | { id: string; phase: "failed"; message: string };

export function ProjectLibrary({ openingId, onClose, onRemove, onOpen, onOpenAnalysis, onOpenGsea, projects, returnFocus }: {
  openingId: string;
  onClose: () => void;
  onRemove: (project: Project) => Promise<void>;
  onOpen: (project: Project) => void;
  onOpenAnalysis: (project: Project, analysisId: string) => void;
  onOpenGsea: (project: Project, analysisId: string, gseaId: string) => void;
  projects: Project[];
  returnFocus: HTMLElement;
}) {
  const [removal, setRemoval] = useState<Removal | null>(null);
  const removing = removal?.phase === "removing";
  const [expandedProjectIds, setExpandedProjectIds] = useState<Set<string>>(() => new Set());

  async function removeProject(project: Project) {
    if (removing || openingId) return;
    setRemoval({ id: project.id, phase: "removing" });
    try {
      await onRemove(project);
      setRemoval(null);
    } catch (error) {
      setRemoval({ id: project.id, phase: "failed", message: error instanceof Error ? error.message : String(error) });
    }
  }

  function toggleProject(projectId: string) {
    setExpandedProjectIds((current) => {
      const next = new Set(current);
      if (next.has(projectId)) next.delete(projectId);
      else next.add(projectId);
      return next;
    });
  }

  return (
    <CenterMorphModal open onOpenChange={next => {if (!next && !removing) onClose();}}>
      <CenterMorphModalContent ariaLabel="Manage projects" className="screen-modal" backdropClassName="workspace-modal-backdrop"
        dismissible={!removing} showCloseButton={!removing} returnFocus={returnFocus}>
      <section className="project-library">
        <header className="project-library__header">
          <div><h2 id="project-library-title">Manage projects</h2></div>
        </header>
        <div className="project-library__list">
          {projects.length ? projects.map((project) => {
            const analyses = project.analyses ?? [];
            const expanded = expandedProjectIds.has(project.id);
            const removingProject = removal?.id === project.id ? removal : null;
            const cannotOpen = removing || openingId === project.id;
            const cannotRemove = removing || Boolean(openingId);
            return <section className={`project-library__group${expanded ? " is-expanded" : ""}`} key={project.id}>
              <article className="project-library__row">
                <span className="project-library__icon"><Icon name="folder" /></span>
                <div className="project-library__main">
                  
                  <div><strong>{project.name}</strong><span className={`project-status project-status--${project.status}`}>{project.status}</span></div>
                  <span>{project.inputFileName || "No screen data yet"} · {formatDate(project.updatedAt)}</span>
                  <small title={project.workspacePath}>{fileName(project.workspacePath)}</small>
                  <Button variant="secondary" aria-controls={`project-analyses-${project.id}`} aria-expanded={expanded} className="project-library__disclosure" onClick={() => toggleProject(project.id)} type="button"><Icon name="chevronDown" size={14} /><span>{analyses.length} saved Screen {analyses.length === 1 ? "analysis" : "analyses"}</span></Button>
                </div>
                <div className="project-library__actions">
                  <Button className="primary-button" disabled={cannotOpen} onClick={() => onOpen(project)} type="button"><Icon name="folder" />Open project</Button>
                  <div className={removingProject ? "project-delete-confirm" : undefined}>
                    {removingProject && <>
                      <span>Remove from list? Folder files stay.</span>
                      <Button variant="secondary" disabled={cannotRemove} onClick={() => void removeProject(project)} type="button">
                        {removingProject.phase === "removing" ? "Removing…" : "Remove"}
                      </Button>
                    </>}
                    <Button
                      variant="secondary"
                      aria-label={removingProject ? undefined : `Remove ${project.name} from the project list`}
                      className={removingProject ? undefined : "project-delete-button"}
                      disabled={removingProject ? removing : cannotRemove}
                      onClick={() => setRemoval(removingProject ? null : { id: project.id, phase: "confirm" })}
                      type="button"
                    >
                      {removingProject ? "Cancel" : <Icon name="trash" size={15} />}
                    </Button>
                  </div>
                </div>
              </article>
              {removingProject?.phase === "failed" && <ErrorBanner message={removingProject.message}/>}
              {expanded ? <div className="project-library__analyses" id={`project-analyses-${project.id}`}>
                {analyses.length ? analyses.map((analysis) => <article className="project-library__analysis" key={analysis.id}>
                  <div className="project-library__analysis-main"><span className="project-library__branch-icon"><Icon name="flask" size={15} /></span><div><strong>{analysis.name}</strong><small>{analysis.geneRows.toLocaleString()} gene rows · {formatDate(analysis.completedAt ?? project.updatedAt)}</small></div></div>
                  <div className="project-library__analysis-actions"><Button variant="secondary" className="secondary-button" disabled={cannotOpen} onClick={() => onOpenAnalysis(project, analysis.id)} type="button">Open results</Button></div>
                  {analysis.gseaRuns.length > 0 && <div className="project-library__gsea-runs">
                    <div className="project-library__gsea-label">GSEA runs</div>
                    {analysis.gseaRuns.map((run) => <Button variant="secondary" className="project-library__gsea-run" disabled={cannotOpen} key={run.id} onClick={() => onOpenGsea(project, analysis.id, run.id)} type="button"><Icon name="bar" size={14} /><span><strong>{run.name}</strong><small>{run.pathwayRows.toLocaleString()} pathway rows · {formatDate(run.completedAt ?? project.updatedAt)}</small></span><Icon name="chevronRight" size={14} /></Button>)}
                  </div>}
                </article>) : <div className="project-library__analyses-empty">No completed Screen analyses in this project.</div>}
              </div> : null}
            </section>;
          }) : <div className="project-library__empty"><Icon name="folder" size={25} /><strong>No saved projects yet</strong></div>}
        </div>
      </section>
    </CenterMorphModalContent></CenterMorphModal>
  );
}
