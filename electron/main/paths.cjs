const fs = require("node:fs");
const path = require("node:path");

function relativeWithin(root, target) {
  const relative = path.relative(root, target);
  if (path.isAbsolute(relative) || relative === ".." || relative.startsWith(`..${path.sep}`)) return null;
  return relative;
}

function sameFileIdentity(expected, current) {
  return Boolean(expected && current && expected.dev === current.dev && expected.ino === current.ino);
}

function fileVersion(file, { followLinks = false } = {}) {
  const stat = followLinks ? fs.statSync : fs.lstatSync;
  return stat(file, { bigint: true, throwIfNoEntry: false });
}

function sameFileVersion(expected, current, { renamed = false } = {}) {
  if (!expected || !current) return expected === current;
  return sameFileIdentity(expected, current) && expected.mode === current.mode
    && expected.size === current.size && expected.mtimeNs === current.mtimeNs
    && (renamed || expected.ctimeNs === current.ctimeNs);
}

function realpathWithMissing(target) {
  try {
    return fs.realpathSync(target);
  } catch (error) {
    if (error.code !== "ENOENT" || fs.lstatSync(target, { throwIfNoEntry: false })) throw error;
    const parent = path.dirname(target);
    if (parent === target) throw error;
    return path.join(realpathWithMissing(parent), path.basename(target));
  }
}

function resolveWithin(root, reference, { allowMissing = false } = {}) {
  if (typeof reference !== "string" || !reference || reference.includes("\0")) return null;
  const target = path.resolve(root, reference);
  if (relativeWithin(root, target) === null) return null;
  try {
    const physicalRoot = fs.realpathSync(root);
    const physicalTarget = allowMissing ? realpathWithMissing(target) : fs.realpathSync(target);
    return relativeWithin(physicalRoot, physicalTarget) === null ? null : physicalTarget;
  } catch (error) {
    if (["ENOENT", "ENOTDIR", "ELOOP"].includes(error.code)) return null;
    throw error;
  }
}

function projectRoot() {
  // __dirname is electron/main.
  return path.resolve(__dirname, "../..");
}

function runtimePlatformDirectory() {
  if (process.platform === "darwin" && process.arch === "arm64") return "macos-arm64";
  if (process.platform === "win32" && process.arch === "x64") return "windows-x64";
  return `${process.platform}-${process.arch}`;
}

function analysisRoot(app) {
  return app.isPackaged
    ? path.join(process.resourcesPath, "atop", "analysis")
    : path.join(projectRoot(), "packages", "analysis-engine");
}

function runtimeRoot(app) {
  return app.isPackaged
    ? path.join(process.resourcesPath, "atop")
    : path.join(projectRoot(), "packaging", "runtime", runtimePlatformDirectory());
}

function workerFile(app) {
  return path.join(analysisRoot(app), "inst", "worker", "analysis_worker.R");
}

function readWorkerJson(root, file) {
  return JSON.parse(fs.readFileSync(path.join(root, "inst", "worker", file), "utf8"));
}

const loadAnalysisCommands = root => readWorkerJson(root, "commands.json");
const loadFigureFormats = root => readWorkerJson(root, "figure-formats.json");
const loadScreenMatrixFormats = root => readWorkerJson(root, "screen-matrix-formats.json");

function rendererFile() {
  return path.join(projectRoot(), "dist", "index.html");
}

function preloadFile() {
  return path.join(projectRoot(), "dist", "preload.cjs");
}

module.exports = {
  relativeWithin,
  sameFileIdentity,
  fileVersion,
  sameFileVersion,
  realpathWithMissing,
  resolveWithin,
  projectRoot,
  runtimePlatformDirectory,
  analysisRoot,
  runtimeRoot,
  workerFile,
  loadAnalysisCommands,
  loadFigureFormats,
  loadScreenMatrixFormats,
  rendererFile,
  preloadFile,
};
