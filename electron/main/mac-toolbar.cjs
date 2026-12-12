const { systemPreferences, nativeTheme } = require("electron");
const { events } = require("../ipc/channels.json");

function loadToolbar() {
  if (process.platform !== "darwin" || process.env.ATOP_DISABLE_NATIVE_TOOLBAR === "1") return null;
  try {
    return require("../../dist/atop-toolbar.node");
  } catch (error) {
    console.warn("Using the fallback toolbar.", error.message);
    return null;
  }
}

function bindToolbar(window, menu) {
  const contents = window.webContents;
  let toolbar = window.atopToolbar;
  const dispatch = id => {
    const item = menu.getMenuItemById(id);
    if (item?.enabled && !contents.isDestroyed()) item.click();
  };
  function sendAppearance() {
    if (contents.isDestroyed()) return;
    contents.send(events.appearance, {
      native: Boolean(toolbar),
      accent: systemPreferences.getAccentColor().slice(0, 6),
      transparent: !nativeTheme.prefersReducedTransparency && !nativeTheme.shouldUseHighContrastColors,
    });
  }
  systemPreferences.on("accent-color-changed", sendAppearance);
  nativeTheme.on("updated", sendAppearance);
  window.once("closed", () => {
    systemPreferences.removeListener("accent-color-changed", sendAppearance);
    nativeTheme.removeListener("updated", sendAppearance);
  });
  return state => {
    if (toolbar) {
      const commands = {};
      const order = [];
      function add(id, symbol) {
        const item = menu.getMenuItemById(id);
        order.push(id);
        commands[id] = { label: item.label, symbol, enabled: item.enabled };
      }
      if (state.sidebarAvailable) add("sidebar", "sidebar.left");
      order.push("space");
      if (state.sidebarAvailable) {
        add("folder", "folder");
        add("new", "square.and.pencil");
      } else if (state.welcome) add("settings", "gearshape");
      else add("home", "chevron.backward");
      if (state.previewAvailable) add("preview", "photo");
      if (state.inspectorAvailable) add("inspector", "sidebar.right");
      const subtitle = typeof state.project === "string" ? state.project.slice(0, 120) : "";
      const appearance = state.theme === "dark" || state.theme === "light" ? state.theme : "system";
      try {
        const count = toolbar.sync(window.getNativeWindowHandle(),
          Buffer.from(JSON.stringify({ commands, order, subtitle, appearance })), dispatch);
        if (count !== order.length) throw new Error("Incomplete AppKit toolbar");
        window.atopToolbarItems = count;
      } catch (error) {
        console.warn("AppKit toolbar unavailable", error.message);
        toolbar = null;
      }
    }
    sendAppearance();
  };
}

module.exports = { bindToolbar, loadToolbar };
