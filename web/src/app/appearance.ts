import { readStorage, storageKeys, writeStorage } from "../domain/storage";
import type { Theme } from "../types/atop";

export function preferredTheme(): Theme {
  const saved = readStorage<unknown>(storageKeys.theme, null);
  return saved === "dark" || saved === "light" ? saved : "system";
}

export function applyTheme(theme: Theme) {
  const dark = theme === "system" ? matchMedia("(prefers-color-scheme: dark)").matches : theme === "dark";
  const root = document.documentElement;
  root.classList.toggle("dark", dark);
  root.dataset.theme = dark ? "dark" : "light";
  root.style.colorScheme = root.dataset.theme;
}

export function observeTheme(theme: Theme) {
  const system = matchMedia("(prefers-color-scheme: dark)");
  const update = () => applyTheme(theme);
  update();
  writeStorage(storageKeys.theme, theme);
  if (theme !== "system") return;
  system.addEventListener("change", update);
  return () => system.removeEventListener("change", update);
}

export function applyMacAppearance(appearance: import("@atop-screen/ipc-contracts").MacAppearance) {
  const root = document.documentElement;
  root.classList.toggle("appkit-toolbar", appearance.native);
  root.classList.toggle("mac-vibrancy", appearance.transparent);
  if (!/^[a-f0-9]{6}$/i.test(appearance.accent)) return;
  // Keep the system tint for glyphs. Use a deeper blue behind small white labels.
  const fill = /^(007aff|0a84ff|0088ff)$/i.test(appearance.accent) ? "0071e3" : appearance.accent;
  const [r, g, b] = fill.match(/../g)!.map(hex => {
    const channel = parseInt(hex, 16) / 255;
    return channel <= .04045 ? channel / 12.92 : ((channel + .055) / 1.055) ** 2.4;
  });
  const luminance = .2126 * r + .7152 * g + .0722 * b;
  root.style.setProperty("--mac-accent", "#" + appearance.accent);
  root.style.setProperty("--button-accent", "#" + fill);
  root.style.setProperty("--button-label", luminance > .179 ? "#000" : "#fff");
  root.style.setProperty("--button-shade", luminance > .179 ? "#fff" : "#000");
}
