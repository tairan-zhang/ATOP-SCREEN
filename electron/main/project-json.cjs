const fs = require("node:fs");
const path = require("node:path");
const { randomUUID } = require("node:crypto");
const { resolveWithin, fileVersion, sameFileVersion } = require("./paths.cjs");

function readJsonRevision(filePath) {
  let descriptor;
  try {
    descriptor = fs.openSync(filePath, "r");
  } catch (error) {
    if (error.code === "ENOENT") return { value: undefined, version: undefined };
    throw error;
  }
  try {
    const version = fs.fstatSync(descriptor, { bigint: true });
    const contents = fs.readFileSync(descriptor, "utf8");
    if (!sameFileVersion(version, fs.fstatSync(descriptor, { bigint: true }))) {
      throw new Error("The JSON file changed while reading.");
    }
    return { value: JSON.parse(contents), version };
  } finally {
    fs.closeSync(descriptor);
  }
}

function readWorkspaceJsonRevision(root, reference) {
  const resolved = resolveWithin(root, reference, { allowMissing: true });
  if (!resolved) throw new Error("The saved file is unavailable inside its workspace.");
  return readJsonRevision(resolved);
}

function readWorkspaceJson(root, reference) {
  return readWorkspaceJsonRevision(root, reference).value;
}

function readOptionalWorkspaceJson(root, reference) {
  if (!reference) return undefined;
  try { return readWorkspaceJson(root, reference); }
  catch { return undefined; }
}

function writeNewJson(filePath, value, recordVersion) {
  fs.mkdirSync(path.dirname(filePath), { recursive: true });
  const contents = `${JSON.stringify(value, null, 2)}\n`;
  const descriptor = fs.openSync(filePath, "wx");
  try {
    fs.writeFileSync(descriptor, contents, "utf8");
  } finally {
    try { if (recordVersion) recordVersion(fs.fstatSync(descriptor, { bigint: true })); }
    finally { fs.closeSync(descriptor); }
  }
}

function writeJsonAtomic(filePath, value, { expectedVersion, beforePublish }) {
  const temporaryPath = `${filePath}.${randomUUID()}.tmp`;
  let writtenVersion;
  const ownsTemporary = () => writtenVersion && sameFileVersion(writtenVersion, fileVersion(temporaryPath));
  try {
    writeNewJson(temporaryPath, value, version => { writtenVersion = version; });
    beforePublish?.();
    if (!ownsTemporary()) throw new Error("The temporary JSON file changed during saving.");
    const current = fileVersion(filePath, { followLinks: expectedVersion !== undefined });
    if (!sameFileVersion(expectedVersion, current)) {
      throw new Error("The saved JSON file changed during this operation. Try again.");
    }
    fs.renameSync(temporaryPath, filePath);
  } catch (error) {
    try { if (ownsTemporary()) fs.unlinkSync(temporaryPath); }
    catch { /* A failed cleanup leaves a temporary file. */ }
    throw error;
  }
}

module.exports = {
  readJsonRevision, readWorkspaceJsonRevision, readWorkspaceJson, readOptionalWorkspaceJson,
  writeNewJson, writeJsonAtomic,
};
