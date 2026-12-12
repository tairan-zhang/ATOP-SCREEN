import { Button } from "../../vendor/glisse/button";
import { Icon } from "./Icon";

export function ProjectWelcome({ onChoose, onLibrary }: {
  onChoose: (trigger: HTMLButtonElement) => void;
  onLibrary: (trigger: HTMLButtonElement) => void;
}) {
  return <section className="project-welcome">
    <img src={import.meta.env.BASE_URL + "brand/atop-glass.png"} width="104" height="104" alt=""/>
    <h1>ATOP SCREEN</h1>
    <p>Choose a folder to open or create a project. Results are saved there.</p>
    <div className="actions">
      <Button icon={<Icon name="folder"/>} onClick={event => onLibrary(event.currentTarget)}>Manage Projects…</Button>
      <Button variant="filled" onClick={event => onChoose(event.currentTarget)}>Choose Project Folder…</Button>
    </div>
  </section>;
}
