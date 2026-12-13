const test = require("node:test");
const assert = require("node:assert/strict");
const fs = require("node:fs");
const os = require("node:os");
const path = require("node:path");
const { createProjectStore } = require("../electron/main/project-store.cjs");

function fixture(t) {
  const root = fs.mkdtempSync(path.join(os.tmpdir(), "atop-project-"));
  t.after(() => fs.rmSync(root, { recursive: true, force: true }));
  const folderPath = path.join(root, "project");
  fs.mkdirSync(folderPath);
  const store = createProjectStore({ app: { getPath: () => path.join(root, "profile") } });
  const { id: projectId } = store.createProject({ folderPath });
  const manifest = path.join(folderPath, "manifest.json");
  const file = name => {
    const target = path.join(root, name);
    fs.writeFileSync(target, name);
    return target;
  };
  const screen = (key, analysisId) => store.saveAnalysis({
    projectId, analysisId, analysisName: "Same name", sourcePath: file(key + ".tsv"),
    analysis: { checkpointId: key, tables: { genes: [{ key }] }, summary: { geneRows: 1 },
      artifacts: { analysisStateRds: file(key + ".rds") } },
  });
  const child = (parent, key, gseaId) => store.saveGsea({
    projectId, analysisId: parent.analysisId, screenResultFile: parent.screenResultFile,
    gseaId, gmtPath: file("Example.gmt"), config: { note: key },
    gsea: { checkpointId: key, screenCheckpointId: parent.analysis.checkpointId,
      positive: [{ key }], negative: [], artifacts: { gseaStateRds: file(key + ".rds") } },
  });
  const figure = (parent, run, key) => store.saveVisualization({
    projectId, analysisId: parent.analysisId, screenResultFile: parent.screenResultFile,
    gseaResultFile: run?.gseaResultFile,
    visualization: { title: key, plotType: run ? "gsea_running" : "gene_ranking",
      assets: { svg: file(key + ".svg") } },
  });
  const open = (analysisId, gseaId) => store.openProject(projectId, { analysisId, gseaId });
  return { store, folderPath, manifest, screen, child, figure, open };
}

test("reruns append, preserve branches and reopen the exact settings, figures and snapshots", t => {
  const { store, folderPath, manifest, screen, child, figure, open } = fixture(t);
  const a = screen("A");
  const one = child(a, "one");
  figure(a, one, "first");
  const two = child(a, "two", one.gseaId);
  figure(a, two, "second");
  figure(a, null, "shared");
  const b = screen("B", a.analysisId);
  const three = child(b, "three");
  assert.notEqual(a.analysisId, b.analysisId);
  assert.notEqual(one.gseaId, two.gseaId);
  assert.equal(open().workspace.activeGseaId, three.gseaId);
  assert.equal(open(a.analysisId).workspace.activeGseaId, two.gseaId);
  assert.deepEqual(store.listProjects()[0].analyses.map(a => a.gseaRuns.length), [1, 2]);
  assert.equal(store.inspectProjectFolder(folderPath).analysisCount, 2);
  for (const [run, key, title] of [[one, "one", "first"], [two, "two", "second"]]) {
    const { workspace, restore } = open(a.analysisId, run.gseaId);
    assert.equal(workspace.analysis.tables.genes[0].key, "A");
    assert.equal(workspace.gsea.positive[0].key, key);
    assert.equal(workspace.gseaRun.config.note, key);
    assert.equal(fs.readFileSync(restore.gseaStateRds, "utf8"), key + ".rds");
    assert.equal(fs.readFileSync(restore.analysisStateRds, "utf8"), "A.rds");
    assert.deepEqual(workspace.figures.map(x => x.artifact.title), ["shared", title]);
    const svg = workspace.figures[1].artifact.paths.svg;
    assert.equal(path.dirname(path.dirname(path.dirname(svg))), path.dirname(path.join(folderPath, run.gseaResultFile)));
  }
  const before = fs.readFileSync(manifest);
  assert.throws(() => open(a.analysisId, three.gseaId), /unavailable/);
  assert.throws(() => open("missing"), /no longer available/);
  assert.throws(() => figure(b, one, "wrong"), /source pathway/);
  assert.throws(() => child({ ...a, screenResultFile: b.screenResultFile }, "wrong"), /does not match/);
  assert.deepEqual(fs.readFileSync(manifest), before);
  assert.equal(child(a, "four").project.analyses[1].gseaRuns.length, 3);
  assert.equal(open().workspace.activeAnalysisId, a.analysisId);
});

test("archived revisions reopen under their original parent without rewriting old snapshots", t => {
  const { store, manifest, screen, child, figure, open } = fixture(t);
  const a = screen("A");
  const one = child(a, "one");
  figure(a, one, "first");
  child(a, "two");
  const b = screen("B");
  child(b, "three");
  const disk = JSON.parse(fs.readFileSync(manifest));
  const [old, current] = disk.analyses;
  current.screenRevisions = [{ screen: old.screen, input: old.input }];
  current.gseaRevisions = [{ ...old.gseaRuns[0], id: old.gseaRuns[1].id }];
  current.gseaRuns.unshift(old.gseaRuns[1]);
  disk.analyses = [current];
  disk.plots[0].analysisId = current.id;
  fs.writeFileSync(manifest, JSON.stringify(disk));
  const before = fs.readFileSync(manifest);
  const [latest, earlier] = store.listProjects()[0].analyses;
  assert.equal(latest.gseaRuns.length, 1);
  assert.equal(earlier.gseaRuns.length, 2);
  const first = open(earlier.id, earlier.gseaRuns[1].id).workspace;
  assert.equal(first.gsea.positive[0].key, "one");
  assert.equal(first.figures[0].artifact.title, "first");
  assert.equal(open(earlier.id).workspace.gsea.positive[0].key, "two");
  assert.deepEqual(fs.readFileSync(manifest), before);
  const parent = { ...a, analysisId: earlier.id };
  const extra = child(parent, "extra");
  figure(parent, extra, "new");
  assert.equal(open(earlier.id).workspace.figures[0].artifact.title, "new");
  assert.equal(open(b.analysisId).workspace.gsea.positive[0].key, "three");
  assert.equal(JSON.parse(fs.readFileSync(manifest)).analyses.length, 1);
});

test("the full archive survives a move, a failed write and the 20-event activity limit", t => {
  const { store, folderPath, manifest, screen, open } = fixture(t);
  const parent = screen("A");
  const projectId = parent.project.id;
  const request = {
    projectId, analysisId: parent.analysisId, screenResultFile: parent.screenResultFile,
    gmtPath: parent.screenPath, gseaName: "Custom run", gsea: { positive: [], negative: [] },
  };
  let first;
  for (let i = 1; i <= 21; i++) {
    const result = store.saveGsea({ ...request,
      historyEntry: { id: String(i), label: "Demo", detail: "Test", view: "gsea", createdAt: new Date().toISOString() },
    });
    first ??= result.gseaId;
  }
  const before = fs.readFileSync(manifest);
  const inputDir = path.join(folderPath, JSON.parse(before).analyses[0].directory, "gsea");
  assert.throws(() => store.saveGsea({ ...request, gmtPath: path.join(folderPath, "missing.gmt") }), /unavailable/);
  assert.equal(fs.readdirSync(inputDir).length, 21);
  assert.deepEqual(fs.readFileSync(manifest), before);
  const moved = folderPath + "-moved";
  fs.renameSync(folderPath, moved);
  const project = store.createProject({ folderPath: moved });
  const runs = project.analyses[0].gseaRuns;
  assert.equal(runs.length, 21);
  assert.equal(runs[0].name, "Custom run");
  assert.equal(runs.at(-1).id, first);
  const { workspace } = open(parent.analysisId, first);
  assert.equal(workspace.history.length, 20);
  assert.ok(workspace.gseaRun.gmtPath.startsWith(moved + path.sep));
  assert.ok(fs.existsSync(workspace.gseaRun.gmtPath));
});
