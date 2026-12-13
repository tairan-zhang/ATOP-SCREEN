import { useRef, useState, type CSSProperties, type ReactNode } from "react";
import { WorkspaceResizeHandle } from "../workspace-resize";
import { readStorage, storageKeys, writeStorage } from "../domain/storage";

const defaults = { min: 300, preferred: 370, max: 540 };
function preferredWidth() {
  const saved = readStorage<number>(storageKeys.parameterWidth, defaults.preferred);
  return Number.isFinite(saved) && saved >= defaults.min && saved <= defaults.max ? saved : defaults.preferred;
}

export function ParameterPane({ children, inert, hidden }: { children: ReactNode; inert?: boolean; hidden: boolean }) {
  const pane = useRef<HTMLElement>(null);
  const [width, setWidth] = useState(preferredWidth);
  function commit(value: number) {
    setWidth(value);
    writeStorage(storageKeys.parameterWidth, value);
  }
  function limits() {
    const available = pane.current?.parentElement?.clientWidth ?? window.innerWidth;
    return { min: defaults.min, max: Math.max(defaults.min, Math.min(defaults.max, available - 320)) };
  }
  return <aside id="parameter-pane" ref={pane} hidden={hidden} className="parameter-pane" aria-label="Parameters" inert={hidden || inert}
    style={{ "--parameter-width": width + "px" } as CSSProperties}>
    <div className="parameter-scroll screen-page">{children}</div>
    <WorkspaceResizeHandle label="Resize parameters" controls="parameter-pane" target={() => pane.current}
      edge="left" variable="--parameter-width" className="workspace-resize-sidebar"
      limits={limits} onCommit={commit} onReset={() => commit(defaults.preferred)}/>
  </aside>;
}
