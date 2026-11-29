const fs = require("node:fs");
const path = require("node:path");
const { resolveWithin } = require("./paths.cjs");

const inputLabels = { screen: "screen matrix", gmt: "GMT file" };

function absolutePath(value) {
  return typeof value === "string" && path.isAbsolute(value) && !value.includes("\0")
    ? path.resolve(value)
    : null;
}

function realPath(value) {
  try { return fs.realpathSync(value); }
  catch (error) {
    if (["ENOENT", "ENOTDIR", "ELOOP"].includes(error.code)) return null;
    throw error;
  }
}

function createFileAccess({ artifactStore, projectStore }) {
  const selections = { screen: new Map(), gmt: new Map(), project: new Map() };
  const workspaceRoots = () => projectStore.listWorkspaceRoots();

  function scopeRoots(roots) {
    const paths = roots.flatMap((root) => [root, realPath(root)].filter(Boolean));
    return [...new Set(paths)];
  }

  function assetRoots(workspaces = workspaceRoots()) {
    const active = artifactStore.activeRoot();
    const roots = scopeRoots(workspaces);
    return active ? [active, ...roots] : roots;
  }

  function grantSelection(kind, value) {
    if (value === null) return null;
    const selected = absolutePath(value);
    const physical = selected && realPath(selected);
    const info = physical && fs.statSync(physical, { throwIfNoEntry: false });
    if (!info || !(kind === "project" ? info.isDirectory() : info.isFile())) {
      throw new Error("The selected location is no longer available.");
    }
    selections[kind].set(selected, physical);
    selections[kind].set(physical, physical);
    return selected;
  }

  function selectedLocation(kind, value) {
    const expected = selections[kind].get(value);
    return expected && realPath(value) === expected ? expected : null;
  }

  function containedFile(roots, value, allowMissing) {
    for (const root of roots) {
      const resolved = resolveWithin(root, value, { allowMissing });
      if (!resolved) continue;
      const info = fs.statSync(resolved, { throwIfNoEntry: false });
      if (info ? info.isFile() : allowMissing) return resolved;
    }
    return null;
  }

  function input(kind, value) {
    const requested = absolutePath(value);
    const selected = requested && selectedLocation(kind, requested);
    if (selected && fs.statSync(selected, { throwIfNoEntry: false })?.isFile()) return selected;
    const stored = requested && containedFile(scopeRoots(workspaceRoots()), requested, false);
    if (stored) return stored;
    throw new Error(`Choose the ${inputLabels[kind]} again or open it from a saved project.`);
  }

  function projectFolder(value) {
    const requested = absolutePath(value);
    if (requested && (selectedLocation("project", requested) ||
        workspaceRoots().some((root) => path.resolve(root) === requested))) return requested;
    throw new Error("Choose the project folder in the folder picker.");
  }

  function artifactFiles() {
    const roots = assetRoots();
    return (value, { allowMissing = false } = {}) => {
      const requested = absolutePath(value);
      const contained = requested && containedFile(roots, requested, allowMissing);
      if (!contained) throw new Error("The saved analysis file is unavailable inside the ATOP project or runtime.");
      return contained;
    };
  }

  function artifacts(value) {
    if (value == null) return value;
    if (typeof value !== "object" || Array.isArray(value)) throw new TypeError("Artifact paths must be an object");
    const resolve = artifactFiles();
    return Object.fromEntries(Object.entries(value)
      .filter(([, file]) => typeof file === "string")
      .map(([key, file]) => [key, resolve(file)]));
  }

  return { grantSelection, input, projectFolder, workspaceRoots, assetRoots, artifactFiles, artifacts };
}

module.exports = { createFileAccess };
