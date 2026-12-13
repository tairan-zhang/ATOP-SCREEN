import { webUtils, contextBridge, ipcRenderer, type IpcRendererEvent } from "electron";
import type { AnalysisProgress, AtopDesktopApi, MacAppearance, WorkspaceCommand } from "@atop-screen/ipc-contracts";
import { analysis, events, files, projects } from "../ipc/channels.json";

// Keep the underlying error, without Electron's transport prefix.
async function invoke(channel: string, ...args: unknown[]) {
  try {
    return await ipcRenderer.invoke(channel, ...args);
  } catch (error) {
    const message = error instanceof Error ? error.message : String(error);
    const prefix = "Error invoking remote method '" + channel + "': ";
    if (!message.startsWith(prefix)) throw error;
    throw new Error(message.slice(prefix.length).replace(/^Error: /, ""));
  }
}

// Only the isolated preload sees the native File. No path-grant method is exposed.
const receivers = new Map<string, (file: string | null, error: string) => void>();
let target: HTMLElement | null = null;
function highlight(next: HTMLElement | null) {
  if (next === target) return;
  target?.removeAttribute("data-dragging");
  target = next;
  target?.setAttribute("data-dragging", "true");
}
function dropZone(event: DragEvent) {
  if (!event.isTrusted || !event.dataTransfer?.types.includes("Files")) return;
  event.preventDefault();
  const zone = event.target instanceof Element ? event.target.closest<HTMLElement>("[data-file-drop]") : null;
  if (zone && !zone.closest("[inert]") && !document.querySelector("dialog[open]") &&
      receivers.has(zone.dataset.fileDrop ?? "")) return zone;
  return null;
}
window.addEventListener("dragover", event => {
  const zone = dropZone(event);
  if (zone === undefined) return;
  highlight(zone);
  if (event.dataTransfer) event.dataTransfer.dropEffect = zone ? "copy" : "none";
}, true);
window.addEventListener("dragleave", event => {
  if (!(event.relatedTarget instanceof Node && target?.contains(event.relatedTarget))) highlight(null);
}, true);
window.addEventListener("dragend", () => highlight(null), true);
window.addEventListener("drop", async event => {
  const zone = dropZone(event);
  highlight(null);
  const kind = zone?.dataset.fileDrop;
  const data = event.dataTransfer;
  if (!kind || !data) return;
  const receive = receivers.get(kind);
  if (!receive) return;
  if (data.files.length !== 1) return receive(null, "Drop one file at a time.");
  try {
    const file = webUtils.getPathForFile(data.files[0]);
    const selected = await invoke(files.acceptDrop, kind, file);
    if (receive === receivers.get(kind)) receive(selected, "");
  } catch {
    if (receive === receivers.get(kind)) receive(null, "Choose a supported file that is available on this computer.");
  }
}, true);

const bridge = {
  platform: process.platform,
  isDesktop: true,
  files: {
    onDrop: (kind, listener) => {
      receivers.set(kind, listener);
      return () => {
        if (receivers.get(kind) === listener) receivers.delete(kind);
      };
    },
    chooseInputFile: () => invoke(files.chooseInputFile),
    chooseGmtFile: () => invoke(files.chooseGmtFile),
    chooseDirectory: () => invoke(files.chooseDirectory),
    readAssetDataUrl: (filePath) => invoke(files.readAssetDataUrl, filePath),
    readAssetBytes: (filePath) => invoke(files.readAssetBytes, filePath),
    downloadAsset: (filePath) => invoke(files.downloadAsset, filePath),
    downloadArtifacts: (assets, baseName, projectDirectory) => invoke(files.downloadArtifacts, assets, baseName, projectDirectory),
  },
  analysis: {
    start: (payload) => invoke(analysis.start, payload),
    cancel: (taskId) => invoke(analysis.cancel, taskId),
  },
  projects: {
    list: () => invoke(projects.list),
    inspectFolder: (folderPath) => invoke(projects.inspectFolder, folderPath),
    create: (payload) => invoke(projects.create, payload),
    open: (projectId, selection) => invoke(projects.open, projectId, selection),
    saveAnalysis: (payload) => invoke(projects.saveAnalysis, payload),
    saveGsea: (payload) => invoke(projects.saveGsea, payload),
    saveVisualization: (payload) => invoke(projects.saveVisualization, payload),
    delete: (projectId) => invoke(projects.delete, projectId),
  },
  setWorkspaceMenu: state => ipcRenderer.send(events.workspaceState, state),
  onAppearance: listener => {
    const wrapped = (_event: IpcRendererEvent, appearance: MacAppearance) => listener(appearance);
    ipcRenderer.on(events.appearance, wrapped);
    return () => ipcRenderer.removeListener(events.appearance, wrapped);
  },
  onWorkspaceCommand: listener => {
    const wrapped = (_event: IpcRendererEvent, command: WorkspaceCommand) => listener(command);
    ipcRenderer.on(events.workspaceCommand, wrapped);
    return () => ipcRenderer.removeListener(events.workspaceCommand, wrapped);
  },
  onProgress: (listener) => {
    const wrapped = (_event: IpcRendererEvent, payload: AnalysisProgress) => listener(payload);
    ipcRenderer.on(events.analysisProgress, wrapped);
    return () => ipcRenderer.removeListener(events.analysisProgress, wrapped);
  },
} satisfies AtopDesktopApi;

contextBridge.exposeInMainWorld("atop", bridge);
