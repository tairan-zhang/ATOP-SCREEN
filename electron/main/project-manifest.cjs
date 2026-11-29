const path = require("node:path");
const { relativeWithin } = require("./paths.cjs");
const { revisionReference, findGseaRevision, selectAnalysisOutputs } = require("./project-revisions.cjs");
const { isRecord } = require("./project-result-data.cjs");

const PROJECT_VERSION = 2;

function isProjectId(value) {
  return typeof value === "string" && value.trim().length > 0;
}

function isRecordList(value, check = isRecord) {
  return value == null || (Array.isArray(value) && value.every(check));
}

function isAnalysisRecord(value) {
  return isRecord(value)
    && isRecordList(value.screenRevisions)
    && isRecordList(value.gseaRuns)
    && isRecordList(value.gseaRevisions);
}

function decodeProjectManifest(value, workspacePath) {
  if (!isRecord(value) || !isProjectId(value.id) || (value.engine && value.engine !== "atop")) return null;
  if (!isRecordList(value.analyses, isAnalysisRecord)
    || !isRecordList(value.plots, (plot) => plot == null || isRecord(plot))) return null;
  return normalizeProjectManifest(relocateProjectManifest(value, workspacePath));
}

function normalizeProjectManifest({ analysisCount, analysisName, screen, input, gsea, latestPlot, ...manifest }) {
  const hasAnalysisRecords = Array.isArray(manifest.analyses);
  const analyses = hasAnalysisRecords ? manifest.analyses : [];
  if (!analyses.length && screen) {
    const legacyAnalysis = {
      id: "analysis-legacy",
      name: analysisName || "Screen analysis",
      directory: "screen",
      screen,
      input,
      completedAt: screen.completedAt || manifest.completedAt || null,
      gseaRuns: gsea ? [{ id: "gsea-legacy", name: "Pathway enrichment", ...gsea }] : [],
    };
    manifest.analyses = [legacyAnalysis];
    manifest.currentAnalysisId = legacyAnalysis.id;
    manifest.version = PROJECT_VERSION;
  } else {
    manifest.analyses = analyses;
    if (!hasAnalysisRecords) {
      manifest.currentAnalysisId = null;
      manifest.version = PROJECT_VERSION;
    }
    if (!analyses.length) {
      // Some older workspaces can expose saved files without an analysis record.
      if (input) manifest.input = input;
    }
    if (gsea?.resultFile && !analyses.some((analysis) => findGseaRevision(analysis, gsea.resultFile))) {
      manifest.unassignedGsea ??= gsea;
    }
  }
  const plots = Array.isArray(manifest.plots) ? manifest.plots : [];
  const alreadyIndexed = latestPlot && plots.some((plot) => (
    (latestPlot.id && plot?.id === latestPlot.id)
      || (latestPlot.visualizationFile && plot?.visualizationFile === latestPlot.visualizationFile)
  ));
  manifest.plots = latestPlot && !alreadyIndexed ? [latestPlot, ...plots] : plots;
  return manifest;
}

function createWorkspacePathRebaser(root, previousRoots = [], indexedRoot) {
  const locations = [root, ...previousRoots].sort((a, b) => b.length - a.length);
  // Indexed paths belong to the recorded manifest root when locations overlap.
  const candidates = indexedRoot === undefined
    ? locations : [indexedRoot, ...locations.filter(location => location !== indexedRoot)];
  return (reference) => {
    if (typeof reference !== "string" || !path.isAbsolute(reference) || reference.includes("\0")) return reference;
    for (const location of candidates) {
      const local = relativeWithin(location, reference);
      if (local !== null) return path.join(root, local);
    }
    return reference;
  };
}

function relocateProjectManifest(manifest, workspacePath) {
  const current = path.resolve(workspacePath);
  const declaredRoot = manifest.workspacePath;
  const previous = typeof declaredRoot === "string" && path.isAbsolute(declaredRoot) && !declaredRoot.includes("\0")
    ? path.resolve(declaredRoot) : current;
  manifest.workspacePath = workspacePath;

  const storedRoots = Array.isArray(manifest.previousWorkspacePaths) ? manifest.previousWorkspacePaths : [];
  const previousRoots = [...new Set([previous, ...storedRoots]
    .filter((root) => typeof root === "string" && path.isAbsolute(root) && !root.includes("\0"))
    .map((root) => path.resolve(root)))]
    .filter((root) => root !== current);
  if (previousRoots.length) manifest.previousWorkspacePaths = previousRoots;
  else delete manifest.previousWorkspacePaths;

  const relocate = createWorkspacePathRebaser(current, previousRoots, previous);

  function fields(record, names, update = relocate) {
    for (const name of names) {
      if (record && Object.hasOwn(record, name)) record[name] = update(record[name]);
    }
  }

  function revisionFields(record, names) {
    fields(record, names, (reference) => revisionReference(workspacePath, relocate(reference)));
  }

  function paths(record) {
    if (record && typeof record === "object") fields(record, Object.keys(record));
  }

  function screenRevision(revision) {
    fields(revision.input, ["path"]);
    fields(revision.screen, ["inspectionFile", "configFile"]);
    revisionFields(revision.screen, ["resultFile"]);
    paths(revision.screen?.artifacts);
  }

  function pathway(run) {
    if (!run) return;
    fields(run, ["configFile", "sourcePath"]);
    revisionFields(run, ["resultFile", "screenResultFile"]);
    paths(run.artifacts);
  }

  function figure(plot) {
    if (!plot) return;
    fields(plot, ["artifactFile"]);
    revisionFields(plot, ["visualizationFile", "screenResultFile", "gseaResultFile"]);
    paths(plot.assets);
  }

  fields(manifest, ["historyFile"]);
  paths(manifest.directories);
  screenRevision(manifest);
  pathway(manifest.gsea);
  pathway(manifest.unassignedGsea);
  for (const analysis of manifest.analyses || []) {
    fields(analysis, ["directory"]);
    screenRevision(analysis);
    for (const revision of analysis.screenRevisions || []) screenRevision(revision);
    for (const run of analysis.gseaRuns || []) pathway(run);
    for (const revision of analysis.gseaRevisions || []) pathway(revision);
  }
  figure(manifest.latestPlot);
  for (const plot of manifest.plots || []) figure(plot);
  return manifest;
}

function currentAnalysis(manifest) {
  return manifest.analyses.find((record) => record.id === manifest.currentAnalysisId)
    || manifest.analyses.at(-1);
}

function currentInput(manifest) {
  return currentAnalysis(manifest)?.input ?? manifest.input ?? null;
}

function projectManifestForDisk(manifest) {
  const { screen, gsea, plots } = selectAnalysisOutputs(manifest, currentAnalysis(manifest));
  // Older desktop readers consume a flat view of the current workspace.
  return {
    ...manifest,
    analysisCount: manifest.analyses.length,
    input: currentInput(manifest),
    screen: screen ?? null,
    gsea: gsea ?? null,
    latestPlot: plots[0] ?? null,
  };
}

module.exports = {
  PROJECT_VERSION, isProjectId, decodeProjectManifest, createWorkspacePathRebaser,
  currentAnalysis, currentInput, projectManifestForDisk,
};
