const assert = require("node:assert/strict");
const test = require("node:test");
const { registerFileHandlers } = require("../electron/ipc/files.handlers.cjs");
const { files } = require("../electron/ipc/channels.json");

function exportScenario(projectDirectory, response, folder) {
  const calls = [];
  const handlers = {};
  registerFileHandlers({
    getWindow: () => ({}),
    ipcMain: { handle: (id, handler) => (handlers[id] = handler) },
    dialog: {
      showMessageBox: async (_, options) => {
        calls.push("confirm");
        assert.equal(options.buttons[options.cancelId], "Cancel");
        return { response };
      },
      showOpenDialog: async (_, options) => {
        calls.push("choose");
        assert.equal(options.buttonLabel, "Export");
        return { canceled: !folder, filePaths: [folder] };
      },
    },
    figureFiles: {
      prepareExport: () => ({
        formats: ["svg"],
        projectDirectory,
        saveTo: (directory) => {
          calls.push(directory);
          return [directory + "/mock.svg"];
        },
      }),
    },
  });
  return handlers[files.downloadArtifacts](null, {}, "example").then((result) => ({ calls, result }));
}

test("export to the current project or an alternative folder", async () => {
  assert.deepEqual((await exportScenario("/Project", 0)).calls, ["confirm", "/Project"]);
  assert.deepEqual((await exportScenario("/Project", 1, "/Exports")).calls, [
    "confirm",
    "choose",
    "/Exports",
  ]);
});
test("no project opens one chooser, cancellation never writes", async () => {
  assert.deepEqual(await exportScenario(null, 0), { calls: ["choose"], result: [] });
  assert.deepEqual(await exportScenario("/Project", 2), { calls: ["confirm"], result: [] });
  assert.deepEqual(await exportScenario("/Project", 1), { calls: ["confirm", "choose"], result: [] });
});
