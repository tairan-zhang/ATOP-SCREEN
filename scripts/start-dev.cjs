// Keep the renderer URL local to the Electron child on both cmd.exe and POSIX shells.
const { spawn } = require("node:child_process");
const electron = require("electron");
const child = spawn(electron, ["."], {
  stdio: "inherit",
  env: { ...process.env, ELECTRON_RENDERER_URL: "http://127.0.0.1:5173" },
});
child.on("error", error => { console.error(error); process.exitCode = 1; });
child.on("exit", code => { process.exitCode = code ?? 1; });
