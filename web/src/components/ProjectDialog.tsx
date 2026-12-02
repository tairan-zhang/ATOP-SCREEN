import { Button } from "../../vendor/glisse/button";
import { Input } from "../../vendor/glisse/input";
import { Modal } from "../../vendor/glisse/modal";
import { useId, useRef, useState, type FormEvent } from "react";
import { desktopApi } from "../services/desktop-api";
import { fileName } from "../domain/format";
import type { ProjectFolderInspection } from "@atop-screen/ipc-contracts";
import { Icon } from "./Icon";
import { ErrorBanner } from "./WorkspacePrimitives";

type ProjectDraft = {
  name: string;
  rootPath: string;
  expectedProjectId: string | null;
};

type ProjectDialogProps = {
  onClose: () => void;
  onCreate: (draft: ProjectDraft) => Promise<void>;
  required?: boolean;
};

export function ProjectDialog({ onClose, onCreate, required = false }: ProjectDialogProps) {
  const [name, setName] = useState("");
  const [phase, setPhase] = useState<"idle" | "checking" | "creating">("idle");
  const [inspection, setInspection] = useState<ProjectFolderInspection | null>(null);
  const [error, setError] = useState("");
  const nameInput = useRef<HTMLInputElement>(null);
  const submitButton = useRef<HTMLButtonElement>(null);
  const formId = useId();
  const nameId = useId();
  const canDismiss = !required && phase !== "creating";
  const canSubmit = phase === "idle" && Boolean(name.trim() && inspection);
  const title = !inspection ? "Choose a project folder" : inspection.existing ? "Open project" : "Create project";
  const submitLabel = inspection?.existing
    ? (phase === "creating" ? "Opening project…" : "Open Project")
    : (phase === "creating" ? "Creating project…" : "Create Project");

  async function chooseFolder() {
    if (phase !== "idle") return;
    setPhase("checking");
    try {
      const selected = await desktopApi.pickDirectory();
      if (selected) {
        setError("");
        const folder = await desktopApi.projects.inspectFolder(selected);
        setInspection(folder);
        setName(folder.name);
        window.requestAnimationFrame(() => {
          if (folder.existing) submitButton.current?.focus();
          else {
            nameInput.current?.focus();
            nameInput.current?.select();
          }
        });
      }
    } catch (reason) {
      setInspection(null);
      setError(reason instanceof Error ? reason.message : String(reason));
    } finally {
      setPhase("idle");
    }
  }

  async function submit(event: FormEvent<HTMLFormElement>) {
    event.preventDefault();
    if (!canSubmit || !inspection) return;
    setError("");
    setPhase("creating");
    try {
      await onCreate({
        name: name.trim(),
        rootPath: inspection.folderPath,
        expectedProjectId: inspection.existing ? inspection.project.id : null,
      });
    } catch (reason) {
      setError(reason instanceof Error ? reason.message : String(reason));
    } finally {
      setPhase("idle");
    }
  }

  return (
    <Modal open title={title} className={inspection || error ? "project-modal" : "project-modal project-modal--compact"}
      size="md" dismissible={canDismiss} closeButton={false}
      onOpenChange={next => {if (!next && canDismiss) onClose();}}
      footer={<>
        {canDismiss && <Button onClick={onClose}>Cancel</Button>}
        {inspection
          ? <Button key="submit" variant="filled" ref={submitButton} form={formId} disabled={!canSubmit} type="submit">{submitLabel}</Button>
          : <Button key="choose" autoFocus variant="filled" icon={<Icon name="folder"/>} loading={phase === "checking"}
              onClick={() => void chooseFolder()}>Choose Folder…</Button>}
      </>}>
      <form id={formId} className="project-dialog" onSubmit={event => void submit(event)}>
          {inspection && <div className="project-dialog__body">
            <div className="project-folder-field">
              <Icon name="folder" size={18}/>
              <div className="project-folder-metadata">
                <strong>{inspection.existing ? inspection.name : fileName(inspection.folderPath)}</strong>
                <small className="project-folder-path" title={inspection.folderPath}>{inspection.folderPath}</small>
              </div>
              <Button size="sm" disabled={phase !== "idle"} onClick={() => void chooseFolder()}>
                {phase === "checking" ? "Checking…" : "Change Folder…"}
              </Button>
            </div>
            {!inspection.existing && <div className="project-name-field">
              <label htmlFor={nameId}>Project name</label>
              <Input id={nameId} required disabled={phase !== "idle"}
                ref={nameInput} value={name} onValueChange={setName}/>
            </div>}
            {!inspection.existing && inspection.hasOtherFiles && <small>Project files will be added to this nonempty folder.</small>}
          </div>}
          {error && <ErrorBanner message={error}/>}
      </form>
    </Modal>
  );
}

export type { ProjectDraft };
