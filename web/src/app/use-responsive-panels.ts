import { useCallback, useLayoutEffect, useState, useSyncExternalStore } from "react";
import { readStorage, storageKeys, writeStorage } from "../domain/storage";

// Observe effective CSS pixels, including zoom, without rerendering the
// workbench on every pixel of a window drag.
function widthBelow(width: number) {
  const media = window.matchMedia(`(width < ${width}px)`);
  const subscribe = (notify: () => void) => {
    media.addEventListener("change", notify);
    return () => media.removeEventListener("change", notify);
  };
  return () => useSyncExternalStore(subscribe, () => media.matches);
}
const useNarrowNavigation = widthBelow(1100);
const useNarrowTable = widthBelow(1000);
const useSmallCanvas = widthBelow(740);
const useSmallWithSidebar = widthBelow(942);

export function useResponsivePanels(table: boolean) {
  const narrow = useNarrowNavigation();
  const narrowTable = useNarrowTable();
  const small = useSmallCanvas();
  const smallWithSidebar = useSmallWithSidebar();
  const [preferredHidden, setPreferred] = useState(() => readStorage<boolean>(storageKeys.sidebarHidden, false) === true);
  const [temporaryOpen, setTemporary] = useState(false);
  const sidebarCollapsed = narrow ? !temporaryOpen : preferredHidden;
  const floating = sidebarCollapsed ? small : smallWithSidebar;
  const prioritizeTable = table && narrowTable;
  const [hidden, setHidden] = useState(false);
  const [revealed, setRevealed] = useState(false);
  const inspectorHidden = prioritizeTable ? !revealed : hidden;

  useLayoutEffect(() => {
    if (!narrow) setTemporary(false);
  }, [narrow]);
  useLayoutEffect(() => {
    if (!prioritizeTable) setRevealed(false);
    else if (document.activeElement?.closest("#parameter-pane")) setRevealed(true);
  }, [prioritizeTable]);

  const changeSidebar = useCallback((open: boolean) => {
    if (narrow) setTemporary(open);
    else {
      setPreferred(!open);
      writeStorage(storageKeys.sidebarHidden, !open);
    }
  }, [narrow]);
  const changeInspector = useCallback((open: boolean) => {
    if (prioritizeTable) setRevealed(open);
    else setHidden(!open);
  }, [prioritizeTable]);
  const resetInspector = useCallback(() => {
    setHidden(false);
    setRevealed(false);
  }, []);
  return { sidebarCollapsed, changeSidebar, inspectorHidden, changeInspector, resetInspector, floating };
}
