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

export function useResponsivePanels(view: string, section: string) {
  const table = view === "analysis" || view === "gseaResults";
  const preference = storageKeys.inspectorHidden + "." + view + (view === "visualize" ? "." + section : "");
  const [sidebarWidth, setWidth] = useState(() => {
    const value = readStorage<number | null>(storageKeys.sidebarWidth, null);
    return value !== null && Number.isFinite(value) && value >= 202 && value <= 360 ? value : null;
  });
  const saveSidebarWidth = (width: number | null) => {
    setWidth(width);
    writeStorage(storageKeys.sidebarWidth, width);
  };
  const narrow = useNarrowNavigation();
  const narrowTable = useNarrowTable();
  const small = useSmallCanvas();
  const smallWithSidebar = useSmallWithSidebar();
  const [preferredHidden, setPreferred] = useState(() => readStorage<boolean>(storageKeys.sidebarHidden, false) === true);
  const [temporaryOpen, setTemporary] = useState(false);
  const sidebarCollapsed = narrow ? !temporaryOpen : preferredHidden;
  const prioritizeTable = table && narrowTable;
  const floating = prioritizeTable || (sidebarCollapsed ? small : smallWithSidebar);
  const [hidden, setHidden] = useState(() => readStorage<boolean>(preference, false) === true);
  useLayoutEffect(() => setHidden(readStorage<boolean>(preference, false) === true), [preference, narrow]);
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
    else {
      setHidden(!open);
      if (!narrow) writeStorage(preference, !open);
    }
  }, [prioritizeTable, preference, narrow]);
  const resetInspector = useCallback(() => {
    setRevealed(false);
  }, []);
  return { sidebarWidth, saveSidebarWidth, narrow, sidebarCollapsed, changeSidebar, inspectorHidden, changeInspector, resetInspector, floating };
}
