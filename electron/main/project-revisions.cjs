const path = require("node:path");
const { relativeWithin } = require("./paths.cjs");

// Local result filenames are immutable references relative to the workspace.
function revisionReference(workspacePath, reference) {
  if (typeof reference !== "string" || !reference || reference.includes("\0")) return reference;
  return relativeWithin(workspacePath, path.resolve(workspacePath, reference)) || reference;
}

// Older snapshots may omit the checkpoint ID.
function matchesSourceCheckpoint(actual, expected) {
  return actual == null || (typeof actual === "string" && actual !== "" && actual === expected);
}

function findScreenRevision(analysis, resultFile) {
  if (!analysis || !resultFile || analysis.screen?.resultFile === resultFile) return analysis;
  return (analysis.screenRevisions || []).find((revision) => revision.screen?.resultFile === resultFile) || null;
}

function findGseaRevision(analysis, resultFile) {
  if (!analysis || !resultFile) return null;
  const matches = (run) => run.resultFile === resultFile;
  return analysis.gseaRuns?.find(matches) ?? analysis.gseaRevisions?.find(matches) ?? null;
}

function followsScreen(result, analysis, revision) {
  if (!revision?.screen) return false;
  return result.screenResultFile
    ? result.screenResultFile === revision.screen.resultFile
    : revision === analysis && !analysis.screenRevisions?.length;
}

// Older clients reused run IDs. Project their immutable snapshots as selectable
// branches without relocating files or rewriting the on-disk manifest.
function archiveBranches(manifest) {
  return manifest.analyses.flatMap(owner => {
    const older = (owner.screenRevisions || []).filter(item => item.screen?.resultFile);
    const branches = older.map(item => ({
      ...item, id: "screen:" + item.screen.resultFile, name: item.input?.fileName || owner.name,
      completedAt: item.screen.completedAt, gseaRuns: [],
    }));
    const current = { ...owner, gseaRuns: [] };
    const bySource = new Map(branches.map(branch => [branch.screen.resultFile, branch]));
    const previous = (owner.gseaRevisions || []).filter(run => run.resultFile)
      .map(run => ({ ...run, id: "pathway:" + run.resultFile }));
    for (const run of [...previous, ...(owner.gseaRuns || [])]) {
      const branch = bySource.get(run.screenResultFile) || current;
      branch.gseaRuns.push(run);
    }
    return [...branches, current].map(view => ({ owner, view }));
  });
}

function selectAnalysisOutputs(manifest, analysis, gseaId, ownerId = analysis?.id) {
  const runs = analysis?.gseaRuns || [];
  const explicitGsea = runs.find((run) => run.id === gseaId);
  let revision = analysis;
  if (explicitGsea && analysis.screenRevisions?.length && !explicitGsea.screenResultFile) {
    // Older runs without a source reference keep their saved tables.
    revision = null;
  } else if (explicitGsea) {
    revision = findScreenRevision(analysis, explicitGsea.screenResultFile);
  }

  const compatibleRuns = runs.filter((run) => followsScreen(run, analysis, revision));
  const gsea = explicitGsea || compatibleRuns.find((run) => run.id === analysis?.currentGseaId)
    || compatibleRuns.at(-1) || (!analysis ? manifest.unassignedGsea : null);
  const plotMatches = (plot) => {
    if (!plot) return false;
    if (!analysis) return !plot.analysisId;
    if (plot.analysisId && plot.analysisId !== ownerId) return false;
    if (!followsScreen(plot, analysis, revision)) return false;
    return !plot.gseaResultFile || plot.gseaResultFile === gsea?.resultFile;
  };
  const plots = [];
  const types = new Set();
  for (let index = manifest.plots.length - 1; index >= 0; index -= 1) {
    const plot = manifest.plots[index];
    if (!plotMatches(plot)) continue;
    // Legacy entries can declare the plot type in their result file.
    if (typeof plot.type === "string" && plot.type) {
      if (types.has(plot.type)) continue;
      types.add(plot.type);
    }
    plots.push(plot);
  }
  return { screen: revision?.screen, input: analysis ? revision?.input : manifest.input, gsea, plots };
}

module.exports = {
  archiveBranches,
  revisionReference, matchesSourceCheckpoint, findScreenRevision, findGseaRevision, followsScreen, selectAnalysisOutputs,
};
