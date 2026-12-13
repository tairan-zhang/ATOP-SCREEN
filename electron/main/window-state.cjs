const fs = require("node:fs");
const path = require("node:path");

function fitWindow(saved, screen) {
  const valid = saved && ["x", "y", "width", "height"].every(key => Number.isSafeInteger(saved[key]) &&
    Math.abs(saved[key]) < 100000) && saved.width > 0 && saved.height > 0;
  const area = (valid ? screen.getDisplayMatching(saved) : screen.getPrimaryDisplay()).workArea;
  const minWidth = Math.min(900, area.width);
  const minHeight = Math.min(580, area.height);
  const width = Math.min(area.width, Math.max(minWidth, valid ? saved.width : Math.min(1920, Math.round(area.width * 0.94))));
  const height = Math.min(area.height, Math.max(minHeight, valid ? saved.height : Math.min(1280, Math.round(area.height * 0.94))));
  const x = area.x + (valid ? Math.max(0, Math.min(saved.x - area.x, area.width - width)) : Math.floor((area.width - width) / 2));
  const y = area.y + (valid ? Math.max(0, Math.min(saved.y - area.y, area.height - height)) : Math.floor((area.height - height) / 2));
  return { x, y, width, height, minWidth, minHeight };
}

// Electron reports both window bounds and work areas in logical pixels.
// Only constrain a move when the destination work area has actually changed.
function observeDisplays(window, screen) {
  const signature = ({ id, scaleFactor, workArea: { x, y, width, height } }) => [id, scaleFactor, x, y, width, height].join("/");
  let previous = signature(screen.getDisplayMatching(window.getBounds()));
  let pending;
  function reconcile() {
    if (window.isDestroyed() || window.isFullScreen() || window.isMaximized() || window.isMinimized()) return;
    const current = window.getBounds();
    const next = signature(screen.getDisplayMatching(current));
    if (previous === next) return;
    previous = next;
    const { minWidth, minHeight, ...bounds } = fitWindow(current, screen);
    const [width, height] = window.getMinimumSize();
    if (width !== minWidth || height !== minHeight) window.setMinimumSize(minWidth, minHeight);
    if (Object.keys(bounds).some(key => current[key] !== bounds[key])) window.setBounds(bounds);
  }
  function schedule() {
    clearTimeout(pending);
    pending = setTimeout(reconcile, 180);
  }
  const displayEvents = ["display-added", "display-removed", "display-metrics-changed"];
  const windowEvents = ["move", "moved", "leave-full-screen", "unmaximize", "restore"];
  for (const event of displayEvents) screen.on(event, schedule);
  for (const event of windowEvents) window.on(event, schedule);
  window.once("closed", () => {
    clearTimeout(pending);
    for (const event of displayEvents) screen.off(event, schedule);
    for (const event of windowEvents) window.off(event, schedule);
  });
}

function readWindowState(app, screen) {
  const file = path.join(app.getPath("userData"), "window-state.json");
  let state;
  try {
    state = JSON.parse(fs.readFileSync(file, "utf8"));
  } catch (error) {
    if (error.code !== "ENOENT") console.warn("Ignoring unreadable window state.");
  }
  return {
    bounds: fitWindow(state?.bounds, screen),
    restore(window) {
      observeDisplays(window, screen);
      if (state?.fullscreen === true) window.setFullScreen(true);
      else if (state?.maximized === true) window.maximize();
    },
    save(window) {
      try {
        const value = { bounds: window.getNormalBounds(), maximized: window.isMaximized(), fullscreen: window.isFullScreen() };
        fs.writeFileSync(file + ".tmp", JSON.stringify(value), { mode: 0o600 });
        fs.renameSync(file + ".tmp", file);
      } catch {
        console.warn("Unable to save window position.");
      }
    },
  };
}
module.exports = { fitWindow, readWindowState, observeDisplays };
