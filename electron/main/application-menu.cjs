const { Menu, MenuItem, ipcMain, app } = require("electron");
const { events } = require("../ipc/channels.json");

function installApplicationMenu(window) {
  const win = process.platform === "win32";
  const shortcut = keys => win ? keys.replace("Cmd+Ctrl+S", "Ctrl+B")
    .replace("Cmd+Option+I", "Ctrl+Alt+I").replace("Cmd+", "Ctrl+") : keys;
  const contents = window.webContents;
  const command = (id, label, accelerator) => ({
    id, label, accelerator: shortcut(accelerator), enabled: false,
    click: () => {
      if (!contents.isDestroyed()) contents.send(events.workspaceCommand, id);
    },
  });
  const separator = { type: "separator" };
  const menu = Menu.buildFromTemplate([
    ...win ? [] : [{ label: app.name, submenu: [
      { role: "about" }, separator, command("settings", "Settings…", "Cmd+,"),
      separator, { role: "services" }, separator, { role: "hide" },
      { role: "hideOthers" }, { role: "unhide" }, separator, { role: "quit" },
    ] }],
    { label: "File", submenu: [
      command("new", "New Analysis", "Cmd+N"),
      command("folder", "Choose Project Folder…", "Cmd+O"),
      command("library", "Manage Projects…", "Cmd+Shift+O"),
      ...(win ? [separator, command("settings", "Settings…", "Ctrl+,")] : []),
      separator, { role: "close" },
    ] },
    { role: "editMenu" },
    { label: "View", submenu: [
      command("sidebar", "Hide Sidebar", "Cmd+Ctrl+S"),
      command("inspector", "Show Inspector", "Cmd+Option+I"),
      command("preview", "Show Figure Preview", "Cmd+Shift+P"),
      separator, command("home", "Home", "Cmd+1"), command("analysis", "Analyze Counts", "Cmd+2"),
      command("results", "Screen Results", "Cmd+3"), command("gsea", "Enrich Pathways", "Cmd+4"),
      command("gseaResults", "Pathway Results", "Cmd+5"), command("visualize", "Visualization", "Cmd+6"),
      separator, { role: "resetZoom" }, { role: "zoomIn" }, { role: "zoomOut" },
      separator, { role: "togglefullscreen" },
    ] },
    win ? { label: "Help", submenu: [{ role: "about" }] } : { role: "windowMenu" },
  ]);
  const edit = menu.items.find(item => item.role === "editmenu")?.submenu;
  if (edit) {
    edit.append(new MenuItem(separator));
    edit.append(new MenuItem(command("find", "Filter Rows…", "Cmd+F")));
  }
  Menu.setApplicationMenu(menu);

  const updateToolbar = win ? state => {
    const theme = require("electron").nativeTheme;
    if (["system", "dark", "light"].includes(state.theme) && theme.themeSource !== state.theme)
      theme.themeSource = state.theme;
  } : require("./mac-toolbar.cjs").bindToolbar(window, menu);
  function update(event, state) {
    if (event.sender !== contents || event.senderFrame !== contents.mainFrame || !state) return;
    const available = state.enabled === true;
    for (const id of ["settings", "folder", "library"]) {
      menu.getMenuItemById(id).enabled = available;
    }
    for (const id of ["results", "gsea", "visualize"]) {
      menu.getMenuItemById(id).enabled = available && state.analysis === true;
    }
    menu.getMenuItemById("home").enabled = available && !state.welcome;
    menu.getMenuItemById("analysis").enabled = available && state.sidebarAvailable === true;
    menu.getMenuItemById("home").label = state.sidebarAvailable ? "Home" : "Back to Welcome";
    const find = menu.getMenuItemById("find");
    if (find) find.enabled = available && state.table === true;
    menu.getMenuItemById("new").enabled = available && state.canStart === true;
    menu.getMenuItemById("gseaResults").enabled = available && state.gsea === true;
    menu.getMenuItemById("inspector").enabled = available && state.inspectorAvailable === true;
    menu.getMenuItemById("inspector").label = state.inspector && state.inspectorAvailable ? "Hide Inspector" : "Show Inspector";
    menu.getMenuItemById("preview").enabled = available && state.previewAvailable === true;
    menu.getMenuItemById("preview").label = state.preview ? "Hide Figure Preview" : "Show Figure Preview";
    menu.getMenuItemById("sidebar").enabled = available && state.sidebarAvailable === true;
    menu.getMenuItemById("sidebar").label = state.sidebar ? "Hide Sidebar" : "Show Sidebar";
    updateToolbar(state);
  }
  ipcMain.on(events.workspaceState, update);
  window.once("closed", () => ipcMain.removeListener(events.workspaceState, update));

  contents.on("context-menu", (_event, { isEditable, selectionText, editFlags }) => {
    if (!isEditable && !selectionText) return;
    const items = isEditable ? [
      { role: "undo", enabled: editFlags.canUndo }, { role: "redo", enabled: editFlags.canRedo },
      separator, { role: "cut", enabled: editFlags.canCut }, { role: "copy", enabled: editFlags.canCopy },
      { role: "paste", enabled: editFlags.canPaste }, separator, { role: "selectAll" },
    ] : [{ role: "copy", enabled: editFlags.canCopy }];
    Menu.buildFromTemplate(items).popup({ window });
  });
}

module.exports = { installApplicationMenu };
