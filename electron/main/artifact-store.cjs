const fs = require("node:fs");
const path = require("node:path");
const { sameFileIdentity } = require("./paths.cjs");

const sessionPrefix = "desktop-session-";
const sessionDirectory = new RegExp(`^${sessionPrefix}[A-Za-z0-9]{6}$`);

function createArtifactStore({ app, commands }) {
  const profile = fs.realpathSync(app.getPath("userData"));
  const parent = path.join(profile, "artifacts");
  fs.mkdirSync(parent, { recursive: true, mode: 0o700 });
  if (fs.realpathSync(parent) !== parent) throw new Error("The runtime artifact folder has moved outside the app profile.");

  // Only the Electron instance holding this profile's lock may open the store.
  const root = fs.mkdtempSync(path.join(parent, sessionPrefix));
  for (const entry of fs.readdirSync(parent, { withFileTypes: true })) {
    const directory = path.join(parent, entry.name);
    if (directory === root || !entry.isDirectory() || !sessionDirectory.test(entry.name)) continue;
    try { fs.rmSync(directory, { recursive: true, force: true }); }
    catch (error) { process.stderr.write(`[ATOP artifacts] Could not remove an earlier session: ${error.message}\n`); }
  }

  function activeRoot() {
    const info = fs.lstatSync(root, { throwIfNoEntry: false });
    return info?.isDirectory() && fs.realpathSync(root) === root ? root : null;
  }

  function prepareRequest(id, request) {
    const payload = { ...request, id };
    if (commands[request.command]?.writesArtifacts !== true) return { payload };
    if (!activeRoot()) throw new Error("The runtime artifact folder is no longer available. Restart ATOP SCREEN to continue.");
    const artifactDir = fs.mkdtempSync(path.join(root, `${id}-`));
    const identity = fs.lstatSync(artifactDir, { bigint: true });
    return {
      payload: { ...payload, artifactDir },
      discardOutput() {
        try {
          if (!activeRoot()) return;
          const current = fs.lstatSync(artifactDir, { bigint: true, throwIfNoEntry: false });
          if (sameFileIdentity(identity, current)) {
            fs.rmSync(artifactDir, { recursive: true, force: true });
          }
        } catch (error) {
          process.stderr.write(`[ATOP artifacts] Could not remove failed request output: ${error.message}\n`);
        }
      },
    };
  }

  return { activeRoot, prepareRequest };
}

module.exports = { createArtifactStore };
