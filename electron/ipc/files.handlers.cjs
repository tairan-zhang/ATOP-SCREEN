const { files } = require("./channels.json");
function selectedPath(result) {
  return result.canceled ? null : result.filePaths[0] || null;
}

function registerFileHandlers({ ipcMain, dialog, getWindow, fileAccess, figureFiles, screenExtensions }) {
  ipcMain.handle(files.acceptDrop, (event, kind, file) => {
    const contents = getWindow()?.webContents;
    if (!contents || event.sender !== contents || event.senderFrame !== contents.mainFrame)
      throw new Error("File drop outside the main window.");
    const extensions = kind === "screen" ? screenExtensions : kind === "gmt" ? ["gmt"] : [];
    const extension = typeof file === "string" ? require("node:path").extname(file).slice(1).toLowerCase() : "";
    if (!extensions.includes(extension)) throw new Error("Unsupported file type.");
    return fileAccess.grantSelection(kind, file);
  });
  ipcMain.handle(files.chooseInputFile, async () => {
    const result = await dialog.showOpenDialog(getWindow(), {
      title: "Choose Data File",
      properties: ["openFile"],
      filters: [
        { name: "Screen data", extensions: screenExtensions },
        { name: "All files", extensions: ["*"] },
      ],
    });
    return fileAccess.grantSelection("screen", selectedPath(result));
  });

  ipcMain.handle(files.chooseGmtFile, async () => {
    const result = await dialog.showOpenDialog(getWindow(), {
      title: "Choose GMT File",
      properties: ["openFile"],
      filters: [
        { name: "Gene-set files", extensions: ["gmt"] },
        { name: "All files", extensions: ["*"] },
      ],
    });
    return fileAccess.grantSelection("gmt", selectedPath(result));
  });

  ipcMain.handle(files.chooseDirectory, async () => {
    const result = await dialog.showOpenDialog(getWindow(), {
      title: "Choose Project Folder",
      properties: ["openDirectory", "createDirectory"],
    });
    return fileAccess.grantSelection("project", selectedPath(result));
  });

  function handleAsset(channel, action) {
    ipcMain.handle(channel, async (_event, ...args) => {
      try {
        return await action(...args);
      } catch (error) {
        throw new Error(error instanceof Error ? error.message : String(error));
      }
    });
  }
  handleAsset(files.readAssetDataUrl, figureFiles.readDataUrl);
  handleAsset(files.readAssetBytes, figureFiles.readBytes);

  handleAsset(files.downloadAsset, async (assetPath) => {
    const download = figureFiles.prepareDownload(assetPath);
    const result = await dialog.showSaveDialog(getWindow(), {
      title: "Download figure",
      defaultPath: download.name,
      filters: [{ name: download.extension.toUpperCase(), extensions: [download.extension] }],
    });
    return result.canceled || !result.filePath ? null : download.saveTo(result.filePath);
  });

  handleAsset(files.downloadArtifacts, async (assets, baseName, requestedProjectDirectory) => {
    const exportFiles = figureFiles.prepareExport(assets, baseName, requestedProjectDirectory);
    const { projectDirectory, formats } = exportFiles;
    const formatLabel = new Intl.ListFormat("en").format(formats.map(format => format.toUpperCase()));
    if (projectDirectory) {
      const { response } = await dialog.showMessageBox(getWindow(), {
        type: "question",
        buttons: ["Export to Project", "Choose Folder…", "Cancel"],
        defaultId: 0,
        cancelId: 2,
        message: `Export ${formatLabel} to this project?`,
        detail: projectDirectory,
      });
      if (response === 0) return exportFiles.saveTo(projectDirectory);
      if (response !== 1) return [];
    }

    const result = await dialog.showOpenDialog(getWindow(), {
      title: `Export ${formatLabel}`,
      buttonLabel: "Export",
      properties: ["openDirectory", "createDirectory"],
    });
    const directory = selectedPath(result);
    return directory ? exportFiles.saveTo(directory) : [];
  });
}

module.exports = { registerFileHandlers };
