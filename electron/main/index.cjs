const { app, BrowserWindow, dialog, ipcMain } = require("electron");
const { analysisRoot, loadAnalysisCommands, loadFigureFormats, loadScreenMatrixFormats, preloadFile } = require("./paths.cjs");
const { createAnalysisProcess } = require("./analysis-process.cjs");
const { createArtifactStore } = require("./artifact-store.cjs");
const { createMainWindow, loadRenderer } = require("./window-manager.cjs");
const { registerAnalysisHandlers } = require("../ipc/analysis.handlers.cjs");
const { registerFileHandlers } = require("../ipc/files.handlers.cjs");
const { registerProjectHandlers } = require("../ipc/projects.handlers.cjs");
const { createProjectStore } = require("./project-store.cjs");
const { createFileAccess } = require("./file-access.cjs");
const { createFigureFiles } = require("./figure-files.cjs");

function launchDesktop() {
  if (!app.requestSingleInstanceLock()) {
    app.quit();
    return;
  }

  let mainWindow;
  let quitting = false;
  let shutdownComplete = false;
  let analysisProcess;

  app.on("second-instance", () => {
    if (!mainWindow || mainWindow.isDestroyed()) return;
    if (mainWindow.isMinimized()) mainWindow.restore();
    mainWindow.focus();
  });
  app.on("window-all-closed", () => app.quit());
  app.on("before-quit", event => {
    if (shutdownComplete || !analysisProcess) {
      quitting = true;
      return;
    }
    event.preventDefault();
    if (quitting) return;
    quitting = true;
    void analysisProcess.stop().then(() => {
      shutdownComplete = true;
      app.quit();
    });
  });

  app.whenReady().then(async () => {
    if (quitting) return;
    app.setName("ATOP SCREEN");
    mainWindow = createMainWindow({
      BrowserWindow,
      app,
      preload: preloadFile(),
    });
    if (["win32", "darwin"].includes(process.platform)) require("./application-menu.cjs").installApplicationMenu(mainWindow);
    const projectStore = createProjectStore({ app });
    const engine = analysisRoot(app);
    const commands = loadAnalysisCommands(engine);
    const artifactStore = createArtifactStore({ app, commands });
    const fileAccess = createFileAccess({ artifactStore, projectStore });
    analysisProcess = createAnalysisProcess({ app, artifactStore, getWindow: () => mainWindow });
    const figureFiles = createFigureFiles(fileAccess, loadFigureFormats(engine));
    const screenExtensions = Object.keys(loadScreenMatrixFormats(engine));
    registerFileHandlers({ ipcMain, dialog, getWindow: () => mainWindow, fileAccess, figureFiles, screenExtensions });
    registerProjectHandlers({ ipcMain, projectStore, fileAccess });
    registerAnalysisHandlers({ ipcMain, analysisProcess, commands, fileAccess });
    mainWindow.on("closed", () => {
      mainWindow = undefined;
      app.quit();
    });
    analysisProcess.start();
    await loadRenderer({ app, window: mainWindow });
  }).catch((error) => {
    if (quitting) return;
    dialog.showErrorBox("ATOP-SCREEN startup error", error instanceof Error ? error.message : String(error));
    app.quit();
  });
}

launchDesktop();
