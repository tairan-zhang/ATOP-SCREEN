import { Button } from "../../vendor/glisse/button";
import { Input } from "../../vendor/glisse/input";
import { Modal } from "../../vendor/glisse/modal";
import { useEffect, useId, useRef, useState, type FormEvent } from "react";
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
  sheetRef: React.RefObject<HTMLDialogElement | null>;
  closing?: boolean;
  onClose: () => void;
  onCreate: (draft: ProjectDraft) => Promise<void>;
};

export function ProjectDialog({ sheetRef, closing, onClose, onCreate }: ProjectDialogProps) {
  const [name, setName] = useState("");
  const [phase, setPhase] = useState<"idle" | "checking" | "creating">("idle");
  const [inspection, setInspection] = useState<ProjectFolderInspection | null>(null);
  const [error, setError] = useState("");
  const nameInput = useRef<HTMLInputElement>(null);
  const submitButton = useRef<HTMLButtonElement>(null);
  const formId = useId();
  const nameId = useId();
  const canDismiss = phase === "idle";
  const canSubmit = phase === "idle" && Boolean(name.trim() && inspection);
  const title = !inspection ? "Choose Project Folder" : inspection.existing ? "Open Project" : "Create Project";
  const submitLabel = inspection?.existing
    ? (phase === "creating" ? "Opening project…" : "Open Project")
    : (phase === "creating" ? "Creating project…" : "Create Project");

  const requested = useRef(false);
  useEffect(() => {
    if (requested.current) return;
    requested.current = true;
    void chooseFolder();
  }, []);

  useEffect(() => {
    if (closing || phase !== "idle" || !inspection) return;
    if (inspection.existing) submitButton.current?.focus();
    else {
      nameInput.current?.focus();
      nameInput.current?.select();
    }
  }, [inspection, phase, closing]);

  async function chooseFolder() {
    if (phase !== "idle") return;
    setPhase("checking");
    try {
      const selected = await desktopApi.pickDirectory();
      if (!selected && !inspection) {
        onClose();
        return;
      }
      if (selected) {
        setError("");
        const folder = await desktopApi.projects.inspectFolder(selected);
        setInspection(folder);
        setName(folder.name);
      }
    } catch (reason) {
      // A failed replacement must never leave the previous folder actionable.
      setInspection(null);
      setName("");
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

  if (!inspection && !error) return null;

  return (
    <Modal ref={sheetRef} open={!closing} inert={closing} title={title} className={inspection ? "project-modal" : "project-modal project-modal--compact"}
      size="md" dismissible={canDismiss} closeButton={false}
      onOpenChange={next => {if (!next && canDismiss) onClose();}}
      footer={<>
        <Button disabled={!canDismiss} onClick={onClose}>Cancel</Button>
        {inspection
          ? <Button key="submit" variant="filled" ref={submitButton} form={formId} disabled={!canSubmit} type="submit">{submitLabel}</Button>
          : <Button key="choose" autoFocus variant="filled" icon={<Icon name="folder"/>} loading={phase === "checking"}
              onClick={() => void chooseFolder()}>Choose Folder…</Button>}
      </>}>
      <form id={formId} className="project-dialog" onSubmit={event => void submit(event)}>
          {!inspection && <p>Choose another folder or try again.</p>}
          {inspection && <div className="project-dialog__body">
            <div className="project-folder-field">
              <Icon name="folder" size={18}/>
              <div className="project-folder-metadata">
                <strong>{inspection.existing ? inspection.name : fileName(inspection.folderPath)}</strong>
                <small className="project-folder-path" title={inspection.folderPath}>{inspection.folderPath}</small>
              </div>
              <Button type="button" size="sm" disabled={phase !== "idle"} onClick={() => void chooseFolder()}>
                {phase === "checking" ? "Checking…" : "Change Folder…"}
              </Button>
            </div>
            {!inspection.existing && <div className="project-name-field">
              <label htmlFor={nameId}>Project name</label>
              <Input id={nameId} required disabled={phase !== "idle"}
                ref={nameInput} value={name} onValueChange={setName}/>
            </div>}
            {!inspection.existing && inspection.hasOtherFiles && <small>This folder already contains files. New project files will be added here.</small>}
          </div>}
          {error && <ErrorBanner message={error}/>}
      </form>
    </Modal>
  );
}

export type { ProjectDraft };
