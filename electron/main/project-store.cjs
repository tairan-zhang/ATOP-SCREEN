const fs = require("node:fs");
const path = require("node:path");
const { createHash, randomUUID } = require("node:crypto");
const { resolveWithin, sameFileIdentity } = require("./paths.cjs");
const {
  PROJECT_VERSION, isProjectId, decodeProjectManifest, createWorkspacePathRebaser,
  currentAnalysis, currentInput, projectManifestForDisk,
} = require("./project-manifest.cjs");
const {
  archiveBranches, revisionReference, matchesSourceCheckpoint, findScreenRevision, findGseaRevision, followsScreen, selectAnalysisOutputs,
} = require("./project-revisions.cjs");
const { projectLockName } = require("./project-write-lock.cjs");
const { createProjectRegistry } = require("./project-registry.cjs");
const { readWorkspaceJson, readWorkspaceJsonRevision, readOptionalWorkspaceJson, writeNewJson, writeJsonAtomic } = require("./project-json.cjs");
const { isRecord, screenResult, pathwayResult, inputInspection, figureResult, figurePreview } = require("./project-result-data.cjs");

function safeName(value, fallback = "screen-project", { preserveExtension = false } = {}) {
  const limit = 80;
  const name = String(value || fallback).trim().replace(/[^\p{L}\p{N}._-]+/gu, "-").replace(/^-+|-+$/g, "");
  if (!name || name === "." || name === "..") return fallback;
  if (name.length <= limit) return name;

  const extension = preserveExtension ? path.extname(name) : "";
  if (extension.length >= limit) return name.slice(0, limit);
  return name.slice(0, limit - extension.length) + extension;
}

function requireSourceCheckpoint(root, source, actual, label) {
  if (actual == null) return;
  const expected = source?.checkpointId ?? readOptionalWorkspaceJson(root, source?.resultFile)?.checkpointId;
  if (!matchesSourceCheckpoint(actual, expected)) {
    throw new Error(`The output was computed from a different ${label} revision.`);
  }
}

function requireWorkspaceTarget(root, reference) {
  if (!resolveWithin(root, reference, { allowMissing: true })) {
    throw new Error("Project save location is unavailable inside its workspace.");
  }
  return path.resolve(root, reference);
}

function workspaceReference(root, reference) {
  try {
    return resolveWithin(root, reference, { allowMissing: true }) ? path.resolve(root, reference) : null;
  } catch {
    return null;
  }
}

function effectiveRunSettings(config, parameters) {
  return {
    ...(isRecord(config) ? config : {}),
    ...(isRecord(parameters) ? parameters : {}),
  };
}

function readRunSettings(root, configFile, parameters, unavailableResults, label) {
  const savedConfig = readOptionalWorkspaceJson(root, configFile);
  const config = effectiveRunSettings(savedConfig, parameters);
  if (configFile && !isRecord(savedConfig) && !Object.keys(config).length) unavailableResults.add(label);
  return config;
}

function workspaceReferences(root, paths, rebase = value => value) {
  if (!isRecord(paths)) return {};
  return Object.fromEntries(Object.entries(paths).flatMap(([key, value]) => {
    const file = workspaceReference(root, rebase(value));
    return file ? [[key, file]] : [];
  }));
}

function copySnapshotFile(sourcePath, targetDirectory) {
  if (!sourcePath) return null;
  const name = path.basename(sourcePath);
  if (!fs.statSync(sourcePath, { throwIfNoEntry: false })?.isFile()) {
    throw new Error(`The project file "${name}" is unavailable for saving.`);
  }
  fs.mkdirSync(targetDirectory, { recursive: true });
  const targetPath = path.join(targetDirectory, safeName(name, "artifact", { preserveExtension: true }));
  fs.copyFileSync(sourcePath, targetPath, fs.constants.COPYFILE_EXCL);
  return targetPath;
}

function copySnapshotInput(sourcePath, snapshotDirectory, expected) {
  const file = copySnapshotFile(sourcePath, path.join(snapshotDirectory, "input"));
  if (expected == null) return file;
  if (!file) throw new Error("The project input is unavailable for checksum verification.");
  const checksum = createHash("sha256");
  const buffer = Buffer.alloc(1024 * 1024);
  const descriptor = fs.openSync(file, "r");
  try {
    for (let size = fs.readSync(descriptor, buffer); size > 0; size = fs.readSync(descriptor, buffer)) {
      checksum.update(buffer.subarray(0, size));
    }
  } finally {
    fs.closeSync(descriptor);
  }
  if (checksum.digest("hex") !== expected) {
    throw new Error("The project input checksum differs from the input used for analysis.");
  }
  return file;
}

function copyArtifacts(artifacts, targetDirectory) {
  if (!artifacts || typeof artifacts !== "object") return undefined;

  const copies = new Map();
  const entries = Object.entries(artifacts).filter(([, file]) => typeof file === "string");
  if (!entries.length) return undefined;
  return Object.fromEntries(entries.map(([key, sourcePath]) => {
    if (!sourcePath) throw new Error(`The project artifact "${key}" is unavailable for saving.`);
    if (!copies.has(sourcePath)) copies.set(sourcePath, copySnapshotFile(sourcePath, targetDirectory));
    return [key, copies.get(sourcePath)];
  }));
}

function isSavedHistoryEntry(entry) {
  return isRecord(entry) && typeof entry.id === "string" && entry.id.trim().length > 0;
}

function runName(name, file, fallback) {
  const base = typeof file === "string" ? path.parse(file).name : "";
  return (String(name || "").trim() || base || fallback).slice(0, 120);
}

function screenFolder(root, owner, view) {
  const folder = path.dirname(path.resolve(root, view.screen.resultFile));
  return path.basename(folder) === "screen" && owner.id !== "analysis-legacy"
    ? path.dirname(folder) : path.resolve(root, owner.directory);
}

function sourceBranch(manifest, payload) {
  const id = payload.analysisId || manifest.currentAnalysisId;
  const branch = archiveBranches(manifest).find(item => item.view.id === id);
  if (!branch && id) throw new Error("The selected analysis is no longer available.");
  const reference = revisionReference(manifest.workspacePath, payload.screenResultFile);
  if (branch && reference && reference !== branch.view.screen?.resultFile) {
    throw new Error("The selected analysis does not match the saved screen.");
  }
  return branch;
}

function createProjectStore({ app }) {
  const registry = createProjectRegistry(app.getPath("userData"), readProjectManifest);

  function manifestPathFor(workspacePath) {
    return path.join(workspacePath, "manifest.json");
  }

  function readProjectManifest(manifestPath) {
    const workspacePath = path.dirname(manifestPath);
    try {
      const { value, version } = readWorkspaceJsonRevision(workspacePath, path.basename(manifestPath));
      return { manifest: version ? decodeProjectManifest(value, workspacePath) : undefined, version };
    } catch {
      return { manifest: null };
    }
  }

  function writeProjectManifest(manifest, expectedVersion, beforePublish) {
    const destination = requireWorkspaceTarget(manifest.workspacePath, manifestPathFor(manifest.workspacePath));
    writeJsonAtomic(destination, projectManifestForDisk(manifest), { expectedVersion, beforePublish });
  }

  function requireProjectFolder(folderPath) {
    if (typeof folderPath !== "string" || !folderPath.trim()) throw new Error("Choose a project folder before continuing");
    const resolved = path.resolve(folderPath);
    if (!fs.existsSync(resolved) || !fs.statSync(resolved).isDirectory()) throw new Error("The selected project folder is not available");
    return resolved;
  }

  function projectDirectories(workspacePath) {
    return {
      input: path.join(workspacePath, "input"),
      screen: path.join(workspacePath, "screen"),
      gsea: path.join(workspacePath, "gsea"),
      analyses: path.join(workspacePath, "analyses"),
      plots: path.join(workspacePath, "plots"),
      temp: path.join(workspacePath, "temp"),
    };
  }

  function ensureProjectDirectories(workspacePath) {
    const directories = projectDirectories(workspacePath);
    const targets = Object.values(directories).map((directory) => requireWorkspaceTarget(workspacePath, directory));
    for (const target of targets) fs.mkdirSync(target, { recursive: true });
    return directories;
  }

  function readProjectHistory(manifest, { allowUnavailable = false } = {}) {
    try {
      const history = readWorkspaceJson(manifest.workspacePath, manifest.historyFile || "history.json");
      if (history === undefined && !manifest.historyFile) return [];
      if (!Array.isArray(history) || !history.every(isSavedHistoryEntry)) {
        throw new Error("Expected a saved history list with entry IDs.");
      }
      return history;
    } catch (error) {
      if (allowUnavailable) return null;
      throw new Error("The saved project history could not be read.", { cause: error });
    }
  }

  function historyForSave(manifest, { history, historyEntry }) {
    const legacy = historyEntry === undefined;
    if (legacy && history == null) return undefined;
    if (!legacy) {
      if (!isRecord(historyEntry)) throw new TypeError("History entry must be an object");
      if (!isSavedHistoryEntry(historyEntry)
          || ["label", "detail", "view", "createdAt"].some(field => typeof historyEntry[field] !== "string")) {
        throw new TypeError("Invalid history entry");
      }
    }
    const submitted = legacy ? history : [historyEntry];
    if (!Array.isArray(submitted)) throw new TypeError("Project history must be a list.");
    if (submitted.length === 0) return undefined;

    const previous = readProjectHistory(manifest);
    // Older clients prepended one new entry to their cached copy of the list.
    const bootstrap = legacy && !manifest.historyFile && previous.length === 0;
    const candidates = bootstrap ? submitted : submitted.slice(0, 1);
    const seen = new Set(previous.map(entry => entry.id));
    const additions = [];
    for (const entry of candidates) {
      if (!isSavedHistoryEntry(entry)) throw new TypeError("Invalid project history entry.");
      if (seen.has(entry.id)) continue;
      additions.push(entry);
      seen.add(entry.id);
    }
    return additions.length ? [...additions, ...previous].slice(0, 20) : previous;
  }

  function inspectProjectFolder(folderPath) {
    const workspacePath = requireProjectFolder(folderPath);
    const manifestPath = manifestPathFor(workspacePath);
    const folderName = path.basename(workspacePath);
    const entries = fs.readdirSync(workspacePath).filter((entry) => entry !== ".DS_Store" && entry !== projectLockName);
    const { manifest } = readProjectManifest(manifestPath);
    if (manifest === undefined) {
      return { existing: false, folderPath: workspacePath, name: folderName, historyCount: 0, analysisCount: 0, hasOtherFiles: entries.length > 0 };
    }
    if (!manifest) {
      throw new Error("The selected folder contains an invalid ATOP project manifest");
    }
    const history = readProjectHistory(manifest, { allowUnavailable: true });
    const project = projectSummary(manifest);
    return {
      existing: true,
      folderPath: workspacePath,
      name: manifest.name || folderName,
      historyCount: history?.length ?? 0,
      analysisCount: project.analysisCount,
      hasOtherFiles: true,
      project,
    };
  }

  function projectSummary(manifest) {
    const analyses = archiveBranches(manifest).map(({ view: analysis }, index) => ({
      runNumber: index + 1,
      id: analysis.id,
      name: analysis.name,
      completedAt: analysis.completedAt || null,
      geneRows: analysis.geneRows == null ? null : Number(analysis.geneRows),
      gseaRuns: analysis.gseaRuns.map((gsea, childIndex) => ({
        id: gsea.id, runNumber: childIndex + 1,
        name: runName(gsea.name === "Pathway enrichment" ? "" : gsea.name, gsea.sourcePath, "Pathway enrichment"),
        completedAt: gsea.completedAt || null, pathwayRows: Number(gsea.pathwayRows || 0),
      })).reverse(),
    })).reverse();
    return {
      id: manifest.id,
      name: manifest.name,
      rootPath: manifest.workspacePath,
      workspacePath: manifest.workspacePath,
      engine: "atop",
      status: manifest.status || "draft",
      analysisCount: analyses.length,
      analyses,
      inputFileName: currentInput(manifest)?.fileName || "",
      createdAt: manifest.createdAt,
      updatedAt: manifest.updatedAt,
      completedAt: manifest.completedAt || null,
    };
  }

  function listProjects() {
    return registry.available().map(projectSummary)
      .sort((left, right) => String(right.updatedAt).localeCompare(String(left.updatedAt)));
  }

  function createProject(input = {}) {
    if (input.expectedProjectId != null && !isProjectId(input.expectedProjectId)) {
      throw new TypeError("Invalid expected project id");
    }
    const workspacePath = requireProjectFolder(input.folderPath);
    const manifestPath = manifestPathFor(workspacePath);
    return projectSummary(registry.register(manifestPath, () => initializeProject(manifestPath, input)));
  }

  function initializeProject(manifestPath, { name: projectName, expectedProjectId }) {
    const workspacePath = path.dirname(manifestPath);
    const { manifest: existing, version } = readProjectManifest(manifestPath);
    let manifest = existing;
    if (manifest === null) throw new Error("The selected folder contains an invalid ATOP project manifest");
    if (expectedProjectId !== undefined && expectedProjectId !== (manifest?.id ?? null)) {
      throw new Error("The project folder changed. Choose the folder again to review its contents.");
    }
    if (!manifest) {
      const folderName = path.basename(workspacePath);
      const name = String(projectName || folderName).trim().slice(0, 120) || folderName;
      const now = new Date().toISOString();
      manifest = {
        id: randomUUID(),
        name,
        engine: "atop",
        status: "draft",
        workspacePath,
        analyses: [],
        currentAnalysisId: null,
        plots: [],
        createdAt: now,
        updatedAt: now,
        completedAt: null,
      };
    }
    manifest.directories = ensureProjectDirectories(workspacePath);
    manifest.version = PROJECT_VERSION;
    writeProjectManifest(manifest, version);
    return manifest;
  }

  function openProject(projectId, selection = {}) {
    const manifest = registry.open(projectId);
    const root = manifest.workspacePath;
    const unavailableResults = new Set();
    function readResult(reference, label, decode, { checkpointId, allowStoredNull = false } = {}) {
      if (!reference) return null;
      const stored = readOptionalWorkspaceJson(root, reference);
      // Earlier snapshots indexed a JSON null file when optional metadata was omitted.
      if (stored === null && allowStoredNull) return null;
      const result = decode(stored);
      if (result && (checkpointId == null || result.checkpointId === checkpointId)) return result;
      unavailableResults.add(label);
      return null;
    }
    const rebaseLegacyPath = createWorkspacePathRebaser(root, manifest.previousWorkspacePaths);
    function savedPaths(indexed, legacy) {
      if (indexed != null) return workspaceReferences(root, indexed);
      if (legacy != null) return workspaceReferences(root, legacy, rebaseLegacyPath);
      return undefined;
    }
    const analysisId = selection.analysisId ?? currentAnalysis(manifest)?.id;
    const branch = archiveBranches(manifest).find(item => item.view.id === analysisId);
    const selectedAnalysis = branch?.view;
    if (selection.analysisId && !branch) throw new Error("The selected analysis is no longer available.");
    if (selection.gseaId && !selectedAnalysis?.gseaRuns.some(run => run.id === selection.gseaId)) {
      throw new Error("The selected GSEA run is unavailable for this analysis.");
    }
    const { screen, input, gsea: currentGsea, plots } = selectAnalysisOutputs(
      manifest, selectedAnalysis, selection.gseaId, branch?.owner.id,
    );
    const inspection = readResult(screen?.inspectionFile, "inspection", (result) =>
      inputInspection(result, input?.fileName || "Count matrix"), { allowStoredNull: true });
    const analysis = readResult(screen?.resultFile, "screen", screenResult, { checkpointId: screen?.checkpointId });
    const analysisStateId = screen?.checkpointId ?? analysis?.checkpointId;
    const gsea = readResult(currentGsea?.resultFile, "gsea", value => {
      if (analysisStateId != null && !matchesSourceCheckpoint(value?.screenCheckpointId, analysisStateId)) return null;
      return pathwayResult(value);
    }, { checkpointId: currentGsea?.checkpointId });
    const screenArtifacts = savedPaths(screen?.artifacts, analysis?.artifacts);
    const gseaArtifacts = savedPaths(currentGsea?.artifacts, gsea?.artifacts);
    const analysisStateRds = screenArtifacts?.analysisStateRds ?? null;
    const gseaStateRds = screen ? gseaArtifacts?.gseaStateRds ?? null : null;
    const gseaStateId = currentGsea?.checkpointId ?? gsea?.checkpointId;

    function readFigure(plot) {
      const pathwayCheckpointId = plot.gseaResultFile && plot.gseaResultFile === currentGsea?.resultFile
        ? gseaStateId : undefined;
      const visualization = readResult(plot.visualizationFile, "figure", value => {
        if (!matchesSourceCheckpoint(value?.screenCheckpointId, analysisStateId)
            || !matchesSourceCheckpoint(value?.gseaCheckpointId, pathwayCheckpointId)) return null;
        return figureResult(value, plot);
      });
      const artifact = readResult(plot.artifactFile, "figure", result => figurePreview(result, plot), { allowStoredNull: true });
      const assets = savedPaths(plot.assets, visualization?.assets ?? artifact?.paths) ?? {};
      const title = visualization?.title ?? artifact?.title ?? (typeof plot.title === "string" ? plot.title : "Figure");
      const hasAssets = Object.keys(assets).length > 0;
      return {
        visualization: visualization ? { ...visualization, assets }
          : hasAssets && typeof plot.type === "string"
            ? { status: "completed", plotType: plot.type, title, assets } : null,
        artifact: artifact ? { ...artifact, paths: assets }
          : hasAssets ? { id: plot.id ?? plot.visualizationFile, title, paths: assets } : null,
      };
    }
    const figures = plots.map(readFigure);
    const latestFigure = figures[0] ?? { visualization: null, artifact: null };
    const inputReference = input?.path ?? rebaseLegacyPath(inspection?.path);
    const screenPath = workspaceReference(root, inputReference) ?? "";
    const screenConfig = screen
      ? readRunSettings(root, screen.configFile, analysis?.summary.parameters, unavailableResults, "screenSettings")
      : null;
    const gseaRun = currentGsea ? {
      gmtPath: workspaceReference(root, currentGsea.sourcePath) ?? "",
      config: readRunSettings(root, currentGsea.configFile, gsea?.parameters, unavailableResults, "gseaSettings"),
    } : null;
    const history = readProjectHistory(manifest, { allowUnavailable: true });
    if (!history) unavailableResults.add("history");
    return {
      project: projectSummary(manifest),
      ...(unavailableResults.size ? { unavailableResults: [...unavailableResults] } : {}),
      workspace: {
        activeAnalysisId: selectedAnalysis?.id || null,
        activeGseaId: currentGsea?.id || null,
        screenResultFile: screen?.resultFile || null,
        gseaResultFile: currentGsea?.resultFile || null,
        screenPath,
        screenConfig,
        inspection: inspection && { ...inspection, path: screenPath },
        analysis: analysis && (screenArtifacts ? { ...analysis, artifacts: screenArtifacts } : analysis),
        gsea: gsea && (gseaArtifacts ? { ...gsea, artifacts: gseaArtifacts } : gsea),
        gseaRun,
        figures,
        ...latestFigure,
        history: history ?? [],
      },
      restore: {
        analysisStateRds,
        gseaStateRds,
        ...(analysisStateRds && typeof analysisStateId === "string" ? { analysisStateId } : {}),
        ...(gseaStateRds && typeof gseaStateId === "string" ? { gseaStateId } : {}),
      },
    };
  }

  function commitSnapshot({ manifest, version }, baseDirectory, history, prepare) {
    const root = manifest.workspacePath;
    const statOptions = { bigint: true, throwIfNoEntry: false };
    const workspaceIdentity = fs.statSync(root, statOptions);
    const base = requireWorkspaceTarget(root, baseDirectory);
    const directory = fs.existsSync(base)
      ? requireWorkspaceTarget(root, path.join(base, "revisions", randomUUID()))
      : base;
    fs.mkdirSync(path.dirname(directory), { recursive: true });
    fs.mkdirSync(directory);
    const snapshotIdentity = fs.lstatSync(directory, statOptions);
    const ownsSnapshot = () =>
      sameFileIdentity(workspaceIdentity, fs.statSync(root, statOptions))
      && resolveWithin(root, directory) !== null
      && sameFileIdentity(snapshotIdentity, fs.lstatSync(directory, statOptions));

    function verifySnapshot() {
      if (!ownsSnapshot()) throw new Error("The project snapshot folder changed during saving.");
    }

    try {
      const result = prepare(directory);
      verifySnapshot();
      if (history) {
        const historyFile = path.join(directory, "history.json");
        writeNewJson(historyFile, history);
        manifest.historyFile = path.relative(manifest.workspacePath, historyFile);
        result.history = history;
      }
      writeProjectManifest(manifest, version, verifySnapshot);
      return result;
    } catch (error) {
      try {
        if (ownsSnapshot()) fs.rmSync(directory, { recursive: true, force: true });
      }
      catch { /* A failed cleanup leaves an unreferenced snapshot. */ }
      throw error;
    }
  }

  function saveAnalysis(revision, payload) {
    const { manifest } = revision;
    const analysisId = payload.analysisId && !manifest.analyses.some(item => item.id === payload.analysisId)
      ? payload.analysisId : `analysis-${Date.now()}-${randomUUID().slice(0, 8)}`;
    const analysisName = runName(payload.analysisName, payload.sourcePath, "Screen analysis");
    const analysesRoot = manifest.directories.analyses || path.join(manifest.workspacePath, "analyses");
    manifest.directories.analyses = analysesRoot;
    const analysisDirectory = path.join(analysesRoot, `${safeName(analysisName)}-${safeName(analysisId.slice(-8), "run")}`);
    return commitSnapshot(revision, analysisDirectory, historyForSave(manifest, payload), (snapshotDirectory) => {
      const screenDirectory = path.join(snapshotDirectory, "screen");
      const inputPath = copySnapshotInput(payload.sourcePath, snapshotDirectory, payload.analysis?.summary?.parameters?.input_sha256);
      if (!inputPath) throw new Error("The analysis input file could not be saved");
      const artifacts = copyArtifacts(payload.analysis?.artifacts, screenDirectory);
      const { pairedCountColumns, inputPreview, ...analysis } = payload.analysis ?? {};
      const savedAnalysis = { ...analysis, artifacts };
      const inspection = inputPreview === undefined
        ? payload.inspection : inputInspection(inputPreview, path.basename(payload.sourcePath));
      const savedInspection = inspection ? { ...inspection, path: inputPath } : null;
      const resultFile = path.join(screenDirectory, "analysis-result.json");
      const inspectionFile = path.join(screenDirectory, "inspection.json");
      const configFile = path.join(screenDirectory, "config.json");
      writeNewJson(resultFile, savedAnalysis);
      // Older readers fall back to the latest Screen's preview if this path is absent.
      writeNewJson(inspectionFile, savedInspection);
      const settings = effectiveRunSettings(payload.config, savedAnalysis.summary?.parameters);
      writeNewJson(configFile, settings);
      const now = new Date().toISOString();
      writeNewJson(path.join(screenDirectory, "runs", randomUUID() + ".json"), { completedAt: now, analysisId, input: inputPath, settings });
      manifest.status = "completed";
      const screen = {
        resultFile: revisionReference(manifest.workspacePath, resultFile),
        checkpointId: savedAnalysis.checkpointId,
        inspectionFile: path.relative(manifest.workspacePath, inspectionFile),
        configFile: path.relative(manifest.workspacePath, configFile),
        artifacts: artifacts || {},
        completedAt: now,
      };
      const analysisRecord = {
        id: analysisId,
        name: analysisName,
        directory: path.relative(manifest.workspacePath, analysisDirectory),
        input: { path: inputPath, fileName: path.basename(inputPath) },
        screen,
        geneRows: Number(savedAnalysis.summary?.geneRows || 0),
        completedAt: now,
        gseaRuns: [],
        currentGseaId: null,
      };
      manifest.analyses.push(analysisRecord);
      manifest.currentAnalysisId = analysisId;
      delete manifest.input;
      manifest.updatedAt = now;
      manifest.completedAt = now;
      return {
        project: projectSummary(manifest), analysisId, screenResultFile: screen.resultFile,
        screenPath: analysisRecord.input.path, screenConfig: settings,
        analysis: pairedCountColumns === undefined ? savedAnalysis : { ...savedAnalysis, pairedCountColumns },
        inspection: savedInspection,
      };
    });
  }

  function saveGsea(revision, payload) {
    const { manifest } = revision;
    const branch = sourceBranch(manifest, payload);
    if (!branch) throw new Error("Save a Screen analysis before saving pathway enrichment");
    const { owner: analysis, view: sourceRevision } = branch;
    if (!sourceRevision?.screen?.resultFile) throw new Error("The source screen revision is unavailable");
    requireSourceCheckpoint(manifest.workspacePath, sourceRevision.screen, payload.gsea?.screenCheckpointId, "Screen");
    const gseaId = payload.gseaId && !analysis.gseaRuns?.some(run => run.id === payload.gseaId)
      ? payload.gseaId : `gsea-${Date.now()}-${randomUUID().slice(0, 8)}`;
    const gseaName = runName(payload.gseaName, payload.gmtPath, "Pathway enrichment");
    const parent = screenFolder(manifest.workspacePath, analysis, sourceRevision);
    const baseDirectory = path.join(parent, "gsea", `${safeName(gseaName)}-${safeName(gseaId.slice(-8), "run")}`);
    return commitSnapshot(revision, baseDirectory, historyForSave(manifest, payload), (gseaDirectory) => {
      const sourcePath = copySnapshotInput(payload.gmtPath, gseaDirectory, payload.gsea?.parameters?.gmt_sha256);
      const artifacts = copyArtifacts(payload.gsea?.artifacts, gseaDirectory);
      const savedGsea = { ...payload.gsea, artifacts };
      const resultFile = path.join(gseaDirectory, "gsea-result.json");
      const configFile = path.join(gseaDirectory, "config.json");
      writeNewJson(resultFile, savedGsea);
      const settings = effectiveRunSettings(payload.config, savedGsea.parameters);
      writeNewJson(configFile, settings);
      writeNewJson(path.join(gseaDirectory, "runs", randomUUID() + ".json"), { completedAt: new Date().toISOString(), gseaId, settings });
      const now = new Date().toISOString();
      const gseaRecord = {
        id: gseaId,
        name: gseaName,
        resultFile: revisionReference(manifest.workspacePath, resultFile),
        checkpointId: savedGsea.checkpointId,
        configFile: path.relative(manifest.workspacePath, configFile),
        artifacts: artifacts || {},
        sourcePath,
        completedAt: now,
        pathwayRows: Number((savedGsea.positive?.length || 0) + (savedGsea.negative?.length || 0)),
        screenResultFile: sourceRevision.screen.resultFile,
      };
      (analysis.gseaRuns ??= []).push(gseaRecord);
      if (sourceRevision.id === analysis.id) {
        analysis.currentGseaId = gseaId;
        manifest.currentAnalysisId = analysis.id;
      }
      manifest.updatedAt = now;
      return {
        project: projectSummary(manifest), analysisId: sourceRevision.id, gseaId,
        gseaResultFile: gseaRecord.resultFile, gsea: savedGsea,
        gseaRun: { gmtPath: sourcePath ?? "", config: settings },
      };
    });
  }

  function saveVisualization(revision, payload) {
    const { manifest } = revision;
    const createdAt = new Date().toISOString();
    const plotId = `plot-${Date.now()}-${randomUUID().slice(0, 6)}`;
    const branch = sourceBranch(manifest, payload);
    const activeAnalysis = branch?.owner;
    const sourceRevision = branch && findScreenRevision(activeAnalysis, branch.view.screen?.resultFile);
    if (payload.screenResultFile && !sourceRevision) throw new Error("The source screen revision is unavailable");
    const pathway = findGseaRevision(activeAnalysis, revisionReference(manifest.workspacePath, payload.gseaResultFile));
    if (payload.gseaResultFile && (!pathway || !followsScreen(pathway, activeAnalysis, sourceRevision))) {
      throw new Error("The source pathway revision is unavailable");
    }
    requireSourceCheckpoint(manifest.workspacePath, sourceRevision?.screen, payload.visualization?.screenCheckpointId, "Screen");
    requireSourceCheckpoint(manifest.workspacePath, pathway, payload.visualization?.gseaCheckpointId, "GSEA");
    const plotsRoot = pathway
      ? path.resolve(manifest.workspacePath, path.dirname(pathway.resultFile), "plots")
      : sourceRevision?.screen?.resultFile
        ? path.join(screenFolder(manifest.workspacePath, activeAnalysis, sourceRevision), "plots")
        : manifest.directories.plots;
    return commitSnapshot(revision, path.join(plotsRoot, plotId), null, (plotDirectory) => {
      const assets = copyArtifacts(payload.visualization?.assets, plotDirectory) || {};
      const savedVisualization = { ...payload.visualization, assets };
      const visualizationFile = path.join(plotDirectory, "visualization.json");
      const artifactFile = path.join(plotDirectory, "artifact.json");
      const savedArtifact = payload.artifact ? { ...payload.artifact, paths: assets } : null;
      writeNewJson(visualizationFile, savedVisualization);
      if (savedArtifact) writeNewJson(artifactFile, savedArtifact);
      const plot = {
        id: plotId,
        type: savedVisualization.plotType,
        title: savedVisualization.title,
        assets,
        visualizationFile: revisionReference(manifest.workspacePath, visualizationFile),
        artifactFile: savedArtifact ? path.relative(manifest.workspacePath, artifactFile) : undefined,
        analysisId: activeAnalysis?.id || null,
        screenResultFile: sourceRevision?.screen?.resultFile || null,
        gseaResultFile: pathway?.resultFile || null,
        createdAt,
      };
      manifest.plots.push(plot);
      manifest.updatedAt = createdAt;
      return { project: projectSummary(manifest), visualization: savedVisualization, artifact: savedArtifact };
    });
  }

  function projectWriter(save) {
    return payload => registry.update(payload.projectId, revision => save(revision, payload));
  }

  function listWorkspaceRoots() {
    return registry.available({ allowUnavailableRegistry: true }).map(manifest => path.resolve(manifest.workspacePath));
  }

  return {
    createProject, inspectProjectFolder, listProjects, openProject, deleteProject: registry.remove, listWorkspaceRoots,
    saveAnalysis: projectWriter(saveAnalysis),
    saveGsea: projectWriter(saveGsea),
    saveVisualization: projectWriter(saveVisualization),
  };
}

module.exports = { createProjectStore };
