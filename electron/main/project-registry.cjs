const fs = require("node:fs");
const path = require("node:path");
const { PROJECT_VERSION, isProjectId } = require("./project-manifest.cjs");
const { readJsonRevision, writeJsonAtomic } = require("./project-json.cjs");
const { isRecord } = require("./project-result-data.cjs");
const { withProjectWriteLock } = require("./project-write-lock.cjs");

const invalidRegistry = "The ATOP project registry is invalid.";

function decodeRegistrations(registry) {
  if (!isRecord(registry) || !Array.isArray(registry.projects)) throw new Error(invalidRegistry);

  const entries = new Map();
  const paths = new Set();
  for (const entry of registry.projects) {
    if (!isRecord(entry) || !isProjectId(entry.id)
        || typeof entry.manifestPath !== "string" || !path.isAbsolute(entry.manifestPath)
        || entry.manifestPath.includes("\0")) {
      throw new Error(invalidRegistry);
    }
    const manifestPath = path.resolve(entry.manifestPath);
    if (entries.has(entry.id) || paths.has(manifestPath)) throw new Error(invalidRegistry);
    entries.set(entry.id, { ...entry, manifestPath });
    paths.add(manifestPath);
  }
  return entries;
}

function createProjectRegistry(userData, readManifest) {
  const directory = path.join(userData, "projects");
  const registryPath = path.join(directory, "registry.json");
  fs.mkdirSync(directory, { recursive: true });

  function read() {
    let revision;
    try {
      revision = readJsonRevision(registryPath);
    } catch (error) {
      const message = error instanceof SyntaxError ? invalidRegistry : "Could not read the ATOP project registry.";
      throw new Error(message, { cause: error });
    }
    const { value, version } = revision;
    return { registrations: version ? decodeRegistrations(value) : new Map(), version };
  }

  function write(projects, expectedVersion) {
    writeJsonAtomic(registryPath, { version: PROJECT_VERSION, projects }, { expectedVersion });
  }

  function findManifest(entry) {
    const revision = readManifest(entry.manifestPath);
    return revision.manifest?.id === entry.id ? revision : null;
  }

  function requireEntry(registrations, projectId) {
    if (!isProjectId(projectId)) throw new TypeError("Invalid project id");
    const entry = registrations.get(projectId);
    if (!entry || !fs.existsSync(entry.manifestPath)) throw new Error("Project workspace was not found");
    return entry;
  }

  function requireManifest(entry) {
    const manifest = findManifest(entry);
    if (!manifest) throw new Error("Project manifest is invalid");
    return manifest;
  }

  function available({ allowUnavailableRegistry = false } = {}) {
    let registrations;
    try {
      ({ registrations } = read());
    } catch (error) {
      if (allowUnavailableRegistry) return [];
      throw error;
    }
    return [...registrations.values()].flatMap(entry => findManifest(entry)?.manifest ?? []);
  }

  function register(manifestPath, initialize) {
    const { registrations, version } = read();
    const file = path.resolve(manifestPath);
    return withProjectWriteLock(path.dirname(file), () => {
      const manifest = initialize();
      registrations.delete(manifest.id);
      write([
        { id: manifest.id, manifestPath: file },
        ...[...registrations.values()].filter(entry => entry.manifestPath !== file),
      ], version);
      return manifest;
    });
  }

  function open(projectId) {
    return requireManifest(requireEntry(read().registrations, projectId)).manifest;
  }

  function update(projectId, save) {
    const entry = requireEntry(read().registrations, projectId);
    return withProjectWriteLock(path.dirname(entry.manifestPath), () => save(requireManifest(entry)));
  }

  function remove(projectId) {
    const { registrations, version } = read();
    requireManifest(requireEntry(registrations, projectId));
    registrations.delete(projectId);
    write([...registrations.values()], version);
    return true;
  }

  return { available, register, open, update, remove };
}

module.exports = { createProjectRegistry };
