import { useEffect, useRef } from "react";
import { Button } from "../../vendor/glisse/button";
import { Icon } from "./Icon";

export function ProjectWelcome({ onChoose, onLibrary }: {
  onChoose: (trigger: HTMLButtonElement) => void;
  onLibrary: (trigger: HTMLButtonElement) => void;
}) {
  const choose = useRef<HTMLButtonElement>(null);
  useEffect(() => {
    const confirm = (event: KeyboardEvent) => {
      if (event.key !== "Enter" || event.isComposing || event.repeat || event.defaultPrevented ||
          event.metaKey || event.ctrlKey || event.altKey || event.shiftKey) return;
      if (event.target !== document.body && event.target !== document.getElementById("workspace-content")) return;
      if (document.querySelector("dialog[open]") || choose.current?.closest("[inert]")) return;
      event.preventDefault();
      choose.current?.click();
    };
    window.addEventListener("keydown", confirm);
    return () => window.removeEventListener("keydown", confirm);
  }, []);
  return <section className="project-welcome">
    <img src={import.meta.env.BASE_URL + "brand/atop-glass.png"} width="104" height="104" alt=""/>
    <h1>ATOP SCREEN</h1>
    <p>Choose a folder to open or create a project. Results are saved there.</p>
    <div className="actions">
      <Button icon={<Icon name="folder"/>} onClick={event => onLibrary(event.currentTarget)}>Manage Projects…</Button>
      <Button ref={choose} aria-keyshortcuts="Enter" variant="filled" onClick={event => onChoose(event.currentTarget)}>Choose Project Folder…</Button>
    </div>
  </section>;
}
