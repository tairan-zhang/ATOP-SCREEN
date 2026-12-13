import { useEffect, useRef, useState, type KeyboardEvent } from "react";
import type { Project, ProjectSelection } from "@atop-screen/ipc-contracts";
import { Button } from "../../vendor/glisse/button";
import { Modal } from "../../vendor/glisse/modal";
import { useContentChange } from "../app/use-content-change";
import { projectOutline } from "../domain/project-outline";
import { Icon } from "./Icon";
import { ErrorBanner } from "./WorkspacePrimitives";

type Props = {
  sheetRef: React.RefObject<HTMLDialogElement | null>;
  closing?: boolean;
  projects: Project[];
  currentId: string;
  openingId: string;
  openError: string;
  onClearError: () => void;
  onChoose: () => void;
  onClose: () => void;
  onRemove: (project: Project) => Promise<void>;
  onOpen: (project: Project, selection?: ProjectSelection) => void;
  expansion: ReadonlyMap<string, boolean>;
  onExpand: (key: string, open: boolean) => void;
};

export function ProjectLibrary({ sheetRef, closing, projects, currentId, openingId, openError, onClearError, onChoose,
  onClose, onRemove, onOpen, expansion, onExpand }: Props) {
  const rows = projectOutline(projects, expansion, currentId);
  const [selected, setSelected] = useState(() => JSON.stringify([currentId]));
  const active = rows.find(row => row.key === selected) ?? rows[0];
  const [confirm, setConfirm] = useState<Project | null>(null);
  const [removing, setRemoving] = useState(false);
  const [removeError, setRemoveError] = useState("");
  const busy = removing || Boolean(openingId);
  const detailRef = useContentChange<HTMLDivElement>(active?.key ?? "");
  const tree = useRef<HTMLDivElement>(null);
  const removeButton = useRef<HTMLButtonElement>(null);
  const cancelButton = useRef<HTMLButtonElement>(null);
  const chooseButton = useRef<HTMLButtonElement>(null);

  function focusSelected() {
    requestAnimationFrame(() => {
      const target = tree.current?.querySelector<HTMLElement>('[aria-selected="true"]') ?? chooseButton.current;
      target?.focus({ preventScroll: true });
      target?.scrollIntoView({ block: "nearest" });
    });
  }

  useEffect(() => {
    if (openError && !busy && !confirm) focusSelected();
  }, [openError, busy, confirm]);

  function select(key: string) {
    if (busy) return;
    setSelected(key);
    onClearError();
    focusSelected();
  }

  function open(row: typeof active) {
    if (!row || busy || confirm || closing) return;
    const { project, analysis, run } = row;
    if (analysis && run) onOpen(project, { analysisId: analysis.id, gseaId: run.id });
    else if (analysis) onOpen(project, { analysisId: analysis.id });
    else onOpen(project);
  }

  function navigate(event: KeyboardEvent) {
    if (!active || busy || event.nativeEvent.isComposing || event.metaKey || event.altKey || event.ctrlKey) return;
    const index = rows.indexOf(active);
    switch (event.key) {
      case "ArrowUp": select(rows[Math.max(0, index - 1)].key); break;
      case "ArrowDown": select(rows[Math.min(rows.length - 1, index + 1)].key); break;
      case "Home": select(rows[0].key); break;
      case "End": select(rows[rows.length - 1].key); break;
      case "ArrowRight":
        if (active.expanded === false) onExpand(active.key, true);
        else if (active.expanded) select(rows[index + 1].key);
        break;
      case "ArrowLeft":
        if (active.expanded) onExpand(active.key, false);
        else if (active.parent) select(active.parent);
        break;
      case "Enter": if (!event.repeat) open(active); break;
      default: return;
    }
    event.preventDefault();
  }

  function cancelRemoval() {
    setConfirm(null);
    setRemoveError("");
    requestAnimationFrame(() => removeButton.current?.focus());
  }

  async function remove() {
    if (!confirm || busy) return;
    const index = projects.findIndex(project => project.id === confirm.id);
    const next = projects[index + 1] ?? projects[index - 1];
    setRemoving(true);
    setRemoveError("");
    try {
      await onRemove(confirm);
      setSelected(JSON.stringify([next?.id]));
      setConfirm(null);
      focusSelected();
    } catch (error) {
      setRemoveError(error instanceof Error ? error.message : String(error));
      requestAnimationFrame(() => cancelButton.current?.focus());
    } finally {
      setRemoving(false);
    }
  }

  const count = active?.run ? active.run.pathwayRows : active?.analysis?.geneRows;
  const detail = active?.analysis
    ? [active.run && `ATOP ${active.analysis.runNumber || active.analysis.name}`, active.title, count != null && `${count.toLocaleString()} ${count === 1 ? "row" : "rows"}`].filter(Boolean).join(" · ")
    : active?.project.workspacePath;

  return <Modal ref={sheetRef} open={!closing} inert={closing} title={confirm ? "Remove from List?" : "Manage Projects"} className="project-library-modal"
    closeButton={false} dismissible={!busy}
    onOpenChange={next => { if (!next && !busy) confirm ? cancelRemoval() : onClose(); }}
    onKeyDownCapture={event => {
      if (event.key === "Escape" && confirm && !busy) {
        event.preventDefault();
        cancelRemoval();
      }
    }}>
    <section className="project-library" aria-busy={busy}>
      {confirm ? <div className="project-removal">
        <p>Remove <strong>{confirm.name}</strong> from the project list?</p>
        <p>The project folder and its files will stay on disk.</p>
        {removeError && <ErrorBanner message={removeError}/>}
      </div> : <>
        {openError && <ErrorBanner message={openError}/>}
        {active ? <>
          <div className="project-outline" ref={tree} role="tree" aria-label="Projects and saved runs"
            onKeyDown={navigate} inert={busy}>
            {rows.map(row => {
              const level = row.run ? 3 : row.analysis ? 2 : 1;
              return <div key={row.key} role="treeitem" aria-level={level} aria-selected={row === active}
                aria-expanded={row.expanded} tabIndex={row === active ? 0 : -1} title={row.title}
                onClick={() => select(row.key)} onDoubleClick={() => open(row)}>
                <span className="outline-toggle" aria-hidden="true"
                  onClick={event => {
                    if (row.expanded === undefined) return;
                    event.stopPropagation();
                    select(row.key);
                    if (event.detail < 2) onExpand(row.key, !row.expanded);
                  }}
                  onDoubleClick={event => event.stopPropagation()}>
                  {row.expanded !== undefined && <Icon name="chevronRight" size={13}/>}
                </span>
                <Icon name={row.run ? "bar" : row.analysis ? "flask" : "folder"} size={16}/>
                <span className="outline-name">{row.title}</span>
                <span className="outline-date">{row.date}</span>
              </div>;
            })}
          </div>
          <div ref={detailRef} className="outline-detail" title={detail} role="status">{openingId && !closing ? "Opening…" : detail}</div>
        </> : <div className="project-library__empty"><Icon name="folder" size={28}/><strong>No saved projects</strong></div>}
      </>}
    </section>
    <Modal.Footer>
      {confirm ? <>
        <Button ref={cancelButton} disabled={busy} onClick={cancelRemoval}>Cancel</Button>
        <Button destructive disabled={busy} onClick={() => void remove()}>{removing ? "Removing…" : "Remove from List"}</Button>
      </> : <>
        <div className="project-list-actions">
          <Button ref={chooseButton} disabled={busy} variant={active ? undefined : "filled"} onClick={onChoose}>Choose Folder…</Button>
          {active && !active.analysis && <Button ref={removeButton} disabled={busy}
            onClick={() => {
              onClearError();
              setConfirm(active.project);
              requestAnimationFrame(() => cancelButton.current?.focus());
            }}>Remove from List…</Button>}
        </div>
        <Button disabled={busy} onClick={onClose}>Cancel</Button>
        {active && <Button variant="filled" disabled={busy} onClick={() => open(active)}>Open</Button>}
      </>}
    </Modal.Footer>
  </Modal>;
}
