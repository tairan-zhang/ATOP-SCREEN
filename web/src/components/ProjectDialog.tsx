import { Button } from "../../vendor/beui/components/motion/button/base";
import { Input } from "../../vendor/beui/components/motion/input";
import { CenterMorphModal, CenterMorphModalContent } from "../../vendor/beui/components/motion/center-morph-modal";
import { useRef, useState, type FormEvent } from "react";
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
  returnFocus?: HTMLElement;
};

export function ProjectDialog({ onClose, onCreate, required = false, returnFocus }: ProjectDialogProps) {
  const [name, setName] = useState("");
  const [phase, setPhase] = useState<"idle" | "checking" | "creating">("idle");
  const [inspection, setInspection] = useState<ProjectFolderInspection | null>(null);
  const [error, setError] = useState("");
  const nameInput = useRef<HTMLInputElement>(null);
  const submitButton = useRef<HTMLButtonElement>(null);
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
    <CenterMorphModal open onOpenChange={next => {if (!next && canDismiss) onClose();}}>
      <CenterMorphModalContent ariaLabel={title} className="screen-modal project-modal" backdropClassName="workspace-modal-backdrop"
        dismissible={canDismiss} showCloseButton={false} returnFocus={returnFocus}>
        <form aria-labelledby="project-dialog-title" className="project-dialog" onSubmit={event => void submit(event)}>
          <h2 id="project-dialog-title">{title}</h2>
          {inspection && <div className="project-dialog__body">
            <div className="project-folder-field">
              <Icon name="folder" size={18}/>
              <div className="project-folder-metadata">
                <strong>{inspection.existing ? inspection.name : fileName(inspection.folderPath)}</strong>
                <small className="project-folder-path" title={inspection.folderPath}>{inspection.folderPath}</small>
              </div>
              <Button variant="ghost" size="sm" disabled={phase !== "idle"} onClick={() => void chooseFolder()} type="button">
                {phase === "checking" ? "Checking…" : "Change Folder…"}
              </Button>
            </div>
            {!inspection.existing && <Input label="Project name" required disabled={phase !== "idle"}
              ref={nameInput} value={name} onChange={setName}/>}
            {!inspection.existing && inspection.hasOtherFiles && <small>Project files will be added to this nonempty folder.</small>}
          </div>}
          {error && <ErrorBanner message={error}/>}
          <div className="project-dialog__actions">
            {canDismiss && <Button variant="ghost" onClick={onClose} type="button">Cancel</Button>}
            {inspection ? <Button key="submit" ref={submitButton} disabled={!canSubmit} type="submit">{submitLabel}</Button>
              : <Button key="choose" disabled={phase !== "idle"} onClick={() => void chooseFolder()} type="button">
                {phase === "checking" ? "Checking…" : "Choose Folder…"}
              </Button>}
          </div>
        </form>
      </CenterMorphModalContent>
    </CenterMorphModal>
  );
}

export type { ProjectDraft };
