const { rendererFile } = require("./paths.cjs");

function createMainWindow({ BrowserWindow, app, preload }) {
  const mac = process.platform === "darwin";
  const toolbar = mac && require("./mac-toolbar.cjs").loadToolbar();
  const state = require("./window-state.cjs").readWindowState(app, require("electron").screen);
  const window = new BrowserWindow({
    ...state.bounds,
    show: false,
    titleBarStyle: process.platform === "win32" || toolbar ? "default" : mac ? "hiddenInset" : "hidden",
    ...(mac ? { vibrancy: "sidebar", visualEffectState: "followWindow" } : {}),
    ...(mac && !toolbar ? { trafficLightPosition: { x: 19, y: 19 } } : {}),
    backgroundColor: mac ? "#00000000" : require("electron").nativeTheme.shouldUseDarkColors ? "#191919" : "#fafafa",
    webPreferences: {
      nodeIntegration: false,
      contextIsolation: true,
      sandbox: true,
      plugins: true,
      preload,
    },
  });
  window.atopToolbar = toolbar;
  window.on("close", () => state.save(window));
  window.once("ready-to-show", () => {
    // Attaching a native menu can change the initial outer size at fractional DPI.
    // Apply the requested work-area bounds once, after the menu is in place.
    if (process.platform === "win32") {
      const { x, y, width, height } = state.bounds;
      const actual = window.getBounds();
      if (actual.width !== width || actual.height !== height) window.setBounds({ x, y, width, height });
    }
    state.restore(window);
    window.show();
    window.focus();
  });
  window.webContents.setWindowOpenHandler(() => ({ action: "deny" }));
  return window;
}

async function loadRenderer({ app, window }) {
  const devUrl = process.env.ELECTRON_RENDERER_URL || "http://127.0.0.1:5173";
  if (!app.isPackaged && process.env.ELECTRON_RENDERER_URL) {
    await window.loadURL(devUrl);
    if (process.env.ATOP_OPEN_DEVTOOLS === "1") window.webContents.openDevTools({ mode: "detach" });
  } else {
    await window.loadFile(rendererFile());
  }
}

module.exports = { createMainWindow, loadRenderer };
