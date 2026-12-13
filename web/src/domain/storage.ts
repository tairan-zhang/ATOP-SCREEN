import type { Project } from "@atop-screen/ipc-contracts";

export const storageKeys = {
  project: "atop-screen.project",
  history: "atop-screen.history",
  parameterWidth: "atop-screen.parameterWidth",
  sidebarWidth: "atop-screen.sidebarWidth",
  columnWidths: "atop-screen.columnWidths",
  inspectorHidden: "atop-screen.inspectorHidden",
  sidebarHidden: "atop-screen.sidebarHidden",
  theme: "atop-screen.theme",
  rowsPerPage: "atop-screen.rowsPerPage",
};

export const defaultProject: Project = {
  id: "default-project",
  name: "Untitled screen project",
  rootPath: "",
  workspacePath: "",
  engine: "atop",
  status: "draft",
  inputFileName: "",
  createdAt: new Date().toISOString(),
  updatedAt: new Date().toISOString(),
  completedAt: null,
  analysisCount: 0,
};

export function readStorage<T>(key: string, fallback: T): T {
  try {
    const raw = window.localStorage.getItem(key);
    return raw ? (JSON.parse(raw) as T) : fallback;
  } catch {
    return fallback;
  }
}

export function writeStorage<T>(key: string, value: T) {
  try {
    window.localStorage.setItem(key, JSON.stringify(value));
  } catch {
    // Storage is a convenience; analysis state must not depend on it.
  }
}
