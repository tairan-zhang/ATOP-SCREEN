const test = require("node:test");
const assert = require("node:assert/strict");
const { fitWindow } = require("../electron/main/window-state.cjs");
const { registerFileHandlers } = require("../electron/ipc/files.handlers.cjs");
const { files } = require("../electron/ipc/channels.json");

function screenFor(x, y, width, height) {
  const display = { workArea: { x, y, width, height } };
  return { getPrimaryDisplay: () => display, getDisplayMatching: () => display };
}

test("keep a window on a display with negative origin", () => {
  const saved = { x: -1400, y: 100, width: 1050, height: 720 };
  assert.deepEqual(fitWindow(saved, screenFor(-1600, 25, 1600, 980)), {
    ...saved, minWidth: 900, minHeight: 580,
  });
});

test("clamp after disconnecting a display and reject malformed bounds", () => {
  const screen = screenFor(0, 32, 860, 550);
  const safe = { x: 0, y: 32, width: 860, height: 550, minWidth: 860, minHeight: 550 };
  assert.deepEqual(fitWindow({ x: 4800, y: -1000, width: 2000, height: 1200 }, screen), safe);
  assert.deepEqual(fitWindow({ x: "bad", y: NaN }, screen), safe);
});

test("only the current main frame can drop supported files, never project folders", () => {
  const handlers = {};
  const sender = { mainFrame: {} };
  const event = { sender, senderFrame: sender.mainFrame };
  registerFileHandlers({
    ipcMain: { handle: (id, handler) => handlers[id] = handler },
    getWindow: () => ({ webContents: sender }),
    fileAccess: { grantSelection: (kind, file) => [kind, file] },
    screenExtensions: ["tsv"], figureFiles: {},
  });
  const drop = handlers[files.acceptDrop];
  assert.deepEqual(drop(event, "screen", "/A.TSV"), ["screen", "/A.TSV"]);
  assert.deepEqual(drop(event, "gmt", "/A.gmt"), ["gmt", "/A.gmt"]);
  assert.throws(() => drop({ ...event, senderFrame: {} }, "screen", "/A.tsv"));
  assert.throws(() => drop({ ...event, sender: {} }, "screen", "/A.tsv"));
  assert.throws(() => drop(event, "project", "/A.tsv"));
  assert.throws(() => drop(event, "gmt", "/A.tsv"));
  assert.throws(() => drop(event, "screen", "/A.tsv.app"));
});

test("first launch scales to the usable desktop with a cap on large displays", () => {
  assert.deepEqual(fitWindow(null, screenFor(10, 30, 1200, 800)), {
    x: 46, y: 54, width: 1128, height: 752, minWidth: 900, minHeight: 580,
  });
  const large = fitWindow(null, screenFor(0, 0, 3840, 2160));
  assert.deepEqual([large.width, large.height], [1920, 1280]);
});

test("refit after moving displays, changing scale and disconnecting, without interrupting full screen", async () => {
  const { EventEmitter } = require("node:events");
  const { observeDisplays } = require("../electron/main/window-state.cjs");
  let target = screenFor(0, 20, 1888, 952).getPrimaryDisplay();
  let bounds = { x: 120, y: 20, width: 1600, height: 900 };
  let minimum = [900, 580], writes = 0, full = false;
  const screen = Object.assign(new EventEmitter(), { getDisplayMatching: () => target });
  const win = Object.assign(new EventEmitter(), {
    isDestroyed: () => false, isFullScreen: () => full, isMinimized: () => false, isMaximized: () => false,
    getBounds: () => bounds, getMinimumSize: () => minimum,
    setMinimumSize: (...args) => { minimum = args; },
    setBounds: value => { bounds = value; writes++; },
  });
  const settle = () => new Promise(resolve => setTimeout(resolve, 225));
  observeDisplays(win, screen);
  bounds.x = -50;
  win.emit("moved");
  await settle();
  assert.equal(writes, 0);
  target = screenFor(-1314, 22, 1314, 955).getPrimaryDisplay();
  bounds.x = -1314;
  win.emit("moved");
  await settle();
  assert.deepEqual(bounds, { x: -1314, y: 22, width: 1314, height: 900 });
  target = screenFor(-820, 22, 820, 540).getPrimaryDisplay();
  screen.emit("display-metrics-changed");
  screen.emit("display-metrics-changed");
  await settle();
  assert.deepEqual(minimum, [820, 540]);
  assert.deepEqual(bounds, target.workArea);
  full = true;
  target = screenFor(0, 25, 1314, 955).getPrimaryDisplay();
  screen.emit("display-removed");
  await settle();
  assert.equal(writes, 2);
  full = false;
  win.emit("leave-full-screen");
  await settle();
  assert.deepEqual(bounds, { x: 0, y: 25, width: 900, height: 580 });
  assert.deepEqual(minimum, [900, 580]);
  screen.emit("display-added");
  win.emit("closed");
  assert.deepEqual(screen.eventNames(), []);
  assert.deepEqual(win.eventNames(), []);
});
