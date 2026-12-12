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
      title: "Select a CRISPR screen file",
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
      title: "Select a GMT gene-set file",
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
      title: "Choose a project folder",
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
    const cancelId = projectDirectory ? 2 : 1;
    const confirmation = await dialog.showMessageBox(getWindow(), {
      type: "question",
      buttons: projectDirectory ? ["Save to project", "Choose another folder", "Cancel"] : ["Choose folder", "Cancel"],
      defaultId: 0,
      cancelId,
      message: projectDirectory ? `Save ${formatLabel} to this project?` : `Choose a folder for ${formatLabel}`,
      detail: projectDirectory || "The figure will be saved to the folder you choose.",
    });
    if (confirmation.response === cancelId) return [];
    if (confirmation.response === 0 && projectDirectory) return exportFiles.saveTo(projectDirectory);

    const result = await dialog.showOpenDialog(getWindow(), {
      title: `Choose a folder for ${formatLabel}`,
      properties: ["openDirectory", "createDirectory"],
    });
    const directory = selectedPath(result);
    return directory ? exportFiles.saveTo(directory) : [];
  });
}

module.exports = { registerFileHandlers };
