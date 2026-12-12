const fs = require("node:fs");
const path = require("node:path");

function fitWindow(saved, screen) {
  const valid = saved && ["x", "y", "width", "height"].every(key => Number.isSafeInteger(saved[key]) &&
    Math.abs(saved[key]) < 100000) && saved.width > 0 && saved.height > 0;
  const area = (valid ? screen.getDisplayMatching(saved) : screen.getPrimaryDisplay()).workArea;
  const minWidth = Math.min(900, area.width);
  const minHeight = Math.min(580, area.height);
  const width = Math.min(area.width, Math.max(minWidth, valid ? saved.width : 1480));
  const height = Math.min(area.height, Math.max(minHeight, valid ? saved.height : 960));
  const x = area.x + (valid ? Math.max(0, Math.min(saved.x - area.x, area.width - width)) : Math.floor((area.width - width) / 2));
  const y = area.y + (valid ? Math.max(0, Math.min(saved.y - area.y, area.height - height)) : Math.floor((area.height - height) / 2));
  return { x, y, width, height, minWidth, minHeight };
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
module.exports = { fitWindow, readWindowState };
