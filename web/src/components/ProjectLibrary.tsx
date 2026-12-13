import { Button } from "../../vendor/glisse/button";
import { Modal } from "../../vendor/glisse/modal";
import { useRef, useState } from "react";
import type { Project } from "@atop-screen/ipc-contracts";
import { runTitle, runDetail } from "../domain/run-labels";
import { Icon } from "./Icon";
import { ErrorBanner } from "./WorkspacePrimitives";

function formatDate(value: string) {
  const date = new Date(value);
  if (Number.isNaN(date.getTime())) return "—";
  return new Intl.DateTimeFormat(undefined, { dateStyle: "medium", timeStyle: "short" }).format(date);
}

type Removal = { id: string; phase: "confirm" | "removing" } | { id: string; phase: "failed"; message: string };

export function ProjectLibrary({ openingId, openError, onChoose, onClose, onRemove, onOpen, onOpenAnalysis, onOpenGsea, projects }: {
  openingId: string;
  openError: string;
  onClose: () => void;
  onChoose: () => void;
  onRemove: (project: Project) => Promise<void>;
  onOpen: (project: Project) => void;
  onOpenAnalysis: (project: Project, analysisId: string) => void;
  onOpenGsea: (project: Project, analysisId: string, gseaId: string) => void;
  projects: Project[];
}) {
  const [removal, setRemoval] = useState<Removal | null>(null);
  const list = useRef<HTMLDivElement>(null);
  const returnFocus = useRef<HTMLButtonElement | null>(null);
  const cancelRemoval = () => {
    setRemoval(null);
    requestAnimationFrame(() => returnFocus.current?.focus());
  };
  const removing = removal?.phase === "removing";
  const busy = removing || Boolean(openingId);
  const [expandedProjectIds, setExpandedProjectIds] = useState<Set<string>>(() => new Set());

  async function removeProject(project: Project) {
    if (removing || openingId) return;
    setRemoval({ id: project.id, phase: "removing" });
    try {
      const index = projects.indexOf(project);
      await onRemove(project);
      requestAnimationFrame(() => {
        const buttons = list.current?.querySelectorAll<HTMLButtonElement>(".project-library__actions > button:enabled");
        const next = buttons?.[index] ?? buttons?.[index - 1] ?? list.current?.querySelector<HTMLButtonElement>(".project-library__empty button");
        next?.focus();
      });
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
    <Modal open title="Manage Projects" className="project-library-modal" size="md"
      dismissible={!busy} closeButton={!busy}
      onKeyDownCapture={event => {
        if (event.key === "Escape" && removal && !busy) {
          event.preventDefault();
          cancelRemoval();
        }
      }}
      onOpenChange={next => { if (!next && !busy) onClose(); }}>
      <section className="project-library">
        {openError && <ErrorBanner message={openError}/>}
        {openingId && <p role="status">Opening project…</p>}
        <div ref={list} className="project-library__list">
          {projects.length ? projects.map((project) => {
            const analyses = project.analyses ?? [];
            const expanded = expandedProjectIds.has(project.id);
            const removingProject = removal?.id === project.id ? removal : null;
            const cannotOpen = busy || Boolean(removal);
            const cannotRemove = busy || Boolean(removal && !removingProject);
            return <section className={`project-library__group${expanded ? " is-expanded" : ""}`} key={project.id}>
              <article className="project-library__row">
                <span className="project-library__icon"><Icon name="folder" /></span>
                <div className="project-library__main">
                  <strong>{project.name}</strong>
                  <small>{[project.inputFileName, formatDate(project.updatedAt)].filter(Boolean).join(" · ")}</small>
                  <small className="project-library__path" title={project.workspacePath}>{project.workspacePath}</small>
                  {analyses.length > 0 && <Button size="sm" icon={<Icon name={expanded ? "chevronDown" : "chevronRight"}/>}
                    aria-controls={expanded ? `project-analyses-${project.id}` : undefined} aria-expanded={expanded}
                    disabled={cannotOpen} aria-label={`${expanded ? "Hide" : "Show"} saved analyses for ${project.name}`} className="project-library__disclosure" onClick={() => toggleProject(project.id)}>
                    {analyses.length} saved {analyses.length === 1 ? "analysis" : "analyses"}
                  </Button>}
                </div>
                <div className="project-library__actions">
                  <Button aria-label={`Open ${project.name}`} icon={<Icon name="folder"/>} disabled={cannotOpen} onClick={() => onOpen(project)}>{openingId === project.id ? "Opening…" : "Open"}</Button>
                  <div className={removingProject ? "project-delete-confirm" : undefined}>
                    {removingProject && <>
                      <span role="status">Remove from the list? Files stay on disk.</span>
                      <Button destructive disabled={cannotRemove} onClick={() => void removeProject(project)}>
                        {removingProject.phase === "removing" ? "Removing…" : "Remove"}
                      </Button>
                    </>}
                    <Button
                      icon={removingProject ? undefined : <Icon name="remove"/>}
                      title={removingProject ? undefined : "Remove from List…"}
                      aria-label={removingProject ? "Cancel removal" : `Remove ${project.name} from the list`}
                      className={removingProject ? undefined : "project-delete-button"}
                      disabled={removingProject ? removing : cannotRemove}
                      onClick={event => {
                        if (removingProject) return cancelRemoval();
                        returnFocus.current = event.currentTarget;
                        setRemoval({ id: project.id, phase: "confirm" });
                      }}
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
                  <div className="project-library__analysis-main"><span className="project-library__branch-icon"><Icon name="flask" size={15} /></span><div><strong>{runTitle(analysis)}</strong><small>{runDetail(analysis)}</small></div></div>
                  <div className="project-library__analysis-actions"><Button size="sm" aria-label={`Open results for ${runTitle(analysis)}`} disabled={cannotOpen} onClick={() => onOpenAnalysis(project, analysis.id)}>Open Results</Button></div>
                  {analysis.gseaRuns.length > 0 && <div className="project-library__gsea-runs">
                    <div className="project-library__gsea-label">GSEA runs</div>
                    {analysis.gseaRuns.map((run) => <Button size="sm" icon={<Icon name="bar"/>}
                      aria-label={`Open ${runTitle(run)} for ${runTitle(analysis)}`} disabled={cannotOpen} key={run.id} onClick={() => onOpenGsea(project, analysis.id, run.id)}>
                      <span>{runTitle(run)}<small>{runDetail(run)}</small></span>
                    </Button>)}
                  </div>}
                </article>) : <div className="project-library__analyses-empty">No saved analyses.</div>}
              </div> : null}
            </section>;
          }) : <div className="project-library__empty"><Icon name="folder" size={25} /><strong>No saved projects</strong>
            <Button icon={<Icon name="folder"/>} onClick={onChoose}>Choose Project Folder…</Button></div>}
        </div>
      </section>
    </Modal>
  );
}
