import { Button } from "../../vendor/glisse/button";
import { Modal } from "../../vendor/glisse/modal";
import { useState } from "react";
import type { Project } from "@atop-screen/ipc-contracts";
import { fileName } from "../domain/format";
import { Icon } from "./Icon";
import { ErrorBanner } from "./WorkspacePrimitives";

function formatDate(value: string) {
  const date = new Date(value);
  if (Number.isNaN(date.getTime())) return "—";
  return new Intl.DateTimeFormat("en-US", { dateStyle: "medium", timeStyle: "short" }).format(date);
}

type Removal = { id: string; phase: "confirm" | "removing" } | { id: string; phase: "failed"; message: string };

export function ProjectLibrary({ openingId, onClose, onRemove, onOpen, onOpenAnalysis, onOpenGsea, projects }: {
  openingId: string;
  onClose: () => void;
  onRemove: (project: Project) => Promise<void>;
  onOpen: (project: Project) => void;
  onOpenAnalysis: (project: Project, analysisId: string) => void;
  onOpenGsea: (project: Project, analysisId: string, gseaId: string) => void;
  projects: Project[];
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
    <Modal open title="Manage projects" className="project-library-modal" size="md"
      dismissible={!removing} closeButton={!removing} onOpenChange={next => {if (!next && !removing) onClose();}}>
      <section className="project-library">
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
                  
                  <strong>{project.name}</strong>
                  <small>{[project.inputFileName, formatDate(project.updatedAt)].filter(Boolean).join(" · ")}</small>
                  <small className="project-library__path" title={project.workspacePath}>{fileName(project.workspacePath)}</small>
                  {analyses.length > 0 && <Button size="sm" icon={<Icon name={expanded ? "chevronDown" : "chevronRight"}/>}
                    aria-controls={`project-analyses-${project.id}`} aria-expanded={expanded}
                    className="project-library__disclosure" onClick={() => toggleProject(project.id)}>
                    {analyses.length} saved {analyses.length === 1 ? "analysis" : "analyses"}
                  </Button>}
                </div>
                <div className="project-library__actions">
                  <Button variant="filled" icon={<Icon name="folder"/>} disabled={cannotOpen} onClick={() => onOpen(project)}>Open project</Button>
                  <div className={removingProject ? "project-delete-confirm" : undefined}>
                    {removingProject && <>
                      <span>Remove from list? Folder files stay.</span>
                      <Button destructive disabled={cannotRemove} onClick={() => void removeProject(project)}>
                        {removingProject.phase === "removing" ? "Removing…" : "Remove"}
                      </Button>
                    </>}
                    <Button
                      icon={removingProject ? undefined : <Icon name="trash"/>}
                      aria-label={removingProject ? undefined : `Remove ${project.name} from the project list`}
                      className={removingProject ? undefined : "project-delete-button"}
                      disabled={removingProject ? removing : cannotRemove}
                      onClick={() => setRemoval(removingProject ? null : { id: project.id, phase: "confirm" })}
                      type="button"
                    >
                      {removingProject ? "Cancel" : null}
                    </Button>
                  </div>
                </div>
              </article>
              {removingProject?.phase === "failed" && <ErrorBanner message={removingProject.message}/>}
              {expanded ? <div className="project-library__analyses" id={`project-analyses-${project.id}`}>
                {analyses.length ? analyses.map((analysis) => <article className="project-library__analysis" key={analysis.id}>
                  <div className="project-library__analysis-main"><span className="project-library__branch-icon"><Icon name="flask" size={15} /></span><div><strong>{analysis.name}</strong><small>{analysis.geneRows.toLocaleString()} gene rows · {formatDate(analysis.completedAt ?? project.updatedAt)}</small></div></div>
                  <div className="project-library__analysis-actions"><Button size="sm" disabled={cannotOpen} onClick={() => onOpenAnalysis(project, analysis.id)}>Open results</Button></div>
                  {analysis.gseaRuns.length > 0 && <div className="project-library__gsea-runs">
                    <div className="project-library__gsea-label">GSEA runs</div>
                    {analysis.gseaRuns.map((run) => <Button size="sm" icon={<Icon name="bar"/>}
                      disabled={cannotOpen} key={run.id} onClick={() => onOpenGsea(project, analysis.id, run.id)}>
                      {run.name}
                    </Button>)}
                  </div>}
                </article>) : <div className="project-library__analyses-empty">No completed Screen analyses in this project.</div>}
              </div> : null}
            </section>;
          }) : <div className="project-library__empty"><Icon name="folder" size={25} /><strong>No saved projects yet</strong></div>}
        </div>
      </section>
    </Modal>
  );
}
