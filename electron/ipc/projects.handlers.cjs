const { projects } = require("./channels.json");
function requireObject(value, label) {
  if (!value || typeof value !== "object" || Array.isArray(value)) throw new TypeError(`${label} must be an object`);
  return value;
}

function registerProjectHandlers({ ipcMain, projectStore, fileAccess }) {
  function capturedInput(snapshot, original, kind) {
    if (snapshot !== undefined) return fileAccess.artifactFiles()(snapshot);
    return kind === "gmt" && !original ? original : fileAccess.input(kind, original);
  }

  ipcMain.handle(projects.list, () => projectStore.listProjects());
  ipcMain.handle(projects.inspectFolder, (_event, folderPath) => projectStore.inspectProjectFolder(fileAccess.projectFolder(folderPath)));
  ipcMain.handle(projects.create, (_event, payload) => {
    requireObject(payload, "Project");
    const { name, expectedProjectId } = payload;
    return projectStore.createProject({ name, expectedProjectId, folderPath: fileAccess.projectFolder(payload.folderPath) });
  });
  ipcMain.handle(projects.open, (_event, projectId, selection) => {
    const safeSelection = selection && typeof selection === "object" && !Array.isArray(selection) ? selection : {};
    return projectStore.openProject(projectId, safeSelection);
  });
  ipcMain.handle(projects.saveAnalysis, (_event, payload) => {
    requireObject(payload, "Analysis snapshot");
    const { inputSnapshot, ...analysis } = payload.analysis ?? {};
    return projectStore.saveAnalysis({
      ...payload,
      sourcePath: capturedInput(inputSnapshot, payload.sourcePath, "screen"),
      analysis: { ...analysis, artifacts: fileAccess.artifacts(analysis.artifacts) },
    });
  });
  ipcMain.handle(projects.saveGsea, (_event, payload) => {
    requireObject(payload, "GSEA snapshot");
    const { inputSnapshot, ...gsea } = payload.gsea ?? {};
    return projectStore.saveGsea({
      ...payload,
      gmtPath: capturedInput(inputSnapshot, payload.gmtPath, "gmt"),
      gsea: { ...gsea, artifacts: fileAccess.artifacts(gsea.artifacts) },
    });
  });
  ipcMain.handle(projects.saveVisualization, (_event, payload) => {
    requireObject(payload, "Visualization snapshot");
    return projectStore.saveVisualization({
      ...payload,
      visualization: { ...payload.visualization, assets: fileAccess.artifacts(payload.visualization?.assets) },
    });
  });
  ipcMain.handle(projects.delete, (_event, projectId) => projectStore.deleteProject(projectId));
}

module.exports = { registerProjectHandlers };
