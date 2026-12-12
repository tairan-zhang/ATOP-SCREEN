import { Button } from "../../vendor/glisse/button";
import { Icon } from "./Icon";

export function ProjectWelcome({ onChoose, onLibrary }: {
  onChoose: (trigger: HTMLButtonElement) => void;
  onLibrary: (trigger: HTMLButtonElement) => void;
}) {
  return <section className="project-welcome">
    <img src={import.meta.env.BASE_URL + "brand/atop-glass.png"} width="104" height="104" alt=""/>
    <h1>ATOP SCREEN</h1>
    <p>Choose a folder to open a project or create one. Your project files and results are saved in that folder.</p>
    <div className="actions">
      <Button icon={<Icon name="folder"/>} onClick={event => onLibrary(event.currentTarget)}>Manage Projects…</Button>
      <Button aria-label="Choose Folder…" variant="filled" onClick={event => onChoose(event.currentTarget)}>Choose Folder…</Button>
    </div>
  </section>;
}
