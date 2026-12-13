import { useLayoutEffect, useRef, useState, type CSSProperties, type ReactNode } from "react";
import { Icon } from "./Icon";
import { WorkspaceResizeHandle } from "../workspace-resize";
import { readStorage, storageKeys, writeStorage } from "../domain/storage";

const defaults = { min: 300, max: 540, canvas: 480 };
function preferredWidth() {
  const saved = readStorage<number | null>(storageKeys.parameterWidth, null);
  return saved != null && Number.isFinite(saved) && saved >= defaults.min && saved <= defaults.max ? saved : null;
}

export function ParameterPane({ children, inert, hidden, floating, onDismiss }: {
  children: ReactNode; inert?: boolean; hidden: boolean; floating: boolean; onDismiss: () => void;
}) {
  const pane = useRef<HTMLElement>(null);
  const [width, setWidth] = useState(preferredWidth);
  useLayoutEffect(() => {
    if (!floating || hidden || inert) return;
    const node = pane.current;
    if (!node?.contains(document.activeElement)) node?.focus({ preventScroll: true });
  }, [floating, hidden, inert]);
  function commit(value: number | null) {
    setWidth(value);
    writeStorage(storageKeys.parameterWidth, value);
  }
  function limits() {
    const available = pane.current?.parentElement?.clientWidth ?? window.innerWidth;
    return { min: defaults.min, max: Math.max(defaults.min, Math.min(defaults.max, available - defaults.canvas)) };
  }
  return <>
    {floating && !hidden && <div className="inspector-backdrop" aria-hidden="true" onClick={onDismiss}/>}
    <aside id="parameter-pane" ref={pane} hidden={hidden} className="parameter-pane" aria-label="Parameters"
      data-floating={floating || undefined} tabIndex={floating ? -1 : undefined} inert={hidden || inert}
      onKeyDown={event => {
        if (floating && event.key === "Escape" && !event.defaultPrevented && !event.nativeEvent.isComposing) {
          event.preventDefault();
          onDismiss();
        }
      }}
      style={{ "--parameter-width": width === null ? undefined : width + "px" } as CSSProperties}>
    {floating && <div className="inspector-heading"><strong>Parameters</strong>
      <button type="button" aria-label="Close inspector" onClick={onDismiss}><Icon name="close"/></button>
    </div>}
    <div className="parameter-scroll screen-page">{children}</div>
    <WorkspaceResizeHandle label="Resize parameters" controls="parameter-pane" target={() => pane.current}
      edge="left" variable="--parameter-width" className="workspace-resize-sidebar"
      limits={limits} onCommit={commit} onReset={() => commit(null)}/>
    </aside>
  </>;
}
