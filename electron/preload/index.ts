import { contextBridge, ipcRenderer, type IpcRendererEvent } from "electron";
import type { AnalysisProgress, AtopDesktopApi } from "@atop-screen/ipc-contracts";
import { analysis, events, files, projects } from "../ipc/channels.json";

const bridge = {
  platform: process.platform,
  isDesktop: true,
  files: {
    chooseInputFile: () => ipcRenderer.invoke(files.chooseInputFile),
    chooseGmtFile: () => ipcRenderer.invoke(files.chooseGmtFile),
    chooseDirectory: () => ipcRenderer.invoke(files.chooseDirectory),
    readAssetDataUrl: (filePath) => ipcRenderer.invoke(files.readAssetDataUrl, filePath),
    readAssetBytes: (filePath) => ipcRenderer.invoke(files.readAssetBytes, filePath),
    downloadAsset: (filePath) => ipcRenderer.invoke(files.downloadAsset, filePath),
    downloadArtifacts: (assets, baseName, projectDirectory) => ipcRenderer.invoke(files.downloadArtifacts, assets, baseName, projectDirectory),
  },
  analysis: {
    start: (payload) => ipcRenderer.invoke(analysis.start, payload),
    cancel: (taskId) => ipcRenderer.invoke(analysis.cancel, taskId),
  },
  projects: {
    list: () => ipcRenderer.invoke(projects.list),
    inspectFolder: (folderPath) => ipcRenderer.invoke(projects.inspectFolder, folderPath),
    create: (payload) => ipcRenderer.invoke(projects.create, payload),
    open: (projectId, selection) => ipcRenderer.invoke(projects.open, projectId, selection),
    saveAnalysis: (payload) => ipcRenderer.invoke(projects.saveAnalysis, payload),
    saveGsea: (payload) => ipcRenderer.invoke(projects.saveGsea, payload),
    saveVisualization: (payload) => ipcRenderer.invoke(projects.saveVisualization, payload),
    delete: (projectId) => ipcRenderer.invoke(projects.delete, projectId),
  },
  onProgress: (listener) => {
    const wrapped = (_event: IpcRendererEvent, payload: AnalysisProgress) => listener(payload);
    ipcRenderer.on(events.analysisProgress, wrapped);
    return () => ipcRenderer.removeListener(events.analysisProgress, wrapped);
  },
} satisfies AtopDesktopApi;

contextBridge.exposeInMainWorld("atop", bridge);
