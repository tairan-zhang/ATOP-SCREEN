const fs = require("node:fs");
const path = require("node:path");
const { analysisRoot, projectRoot, runtimeRoot, workerFile } = require("./paths.cjs");

function createWorkerLaunch(app) {
  const file = workerFile(app);
  if (!fs.existsSync(file)) throw new Error(`Analysis worker not found: ${file}`);
  const root = runtimeRoot(app);
  const cwd = analysisRoot(app);
  const env = { ...process.env, ATOP_ANALYSIS_ROOT: cwd };
  if (process.platform === "darwin") {
    const launcherPath = app.isPackaged ? root : path.join(projectRoot(), "scripts");
    const runner = app.isPackaged ? ["bundled"] : ["rscript", process.env.ATOP_RSCRIPT || "Rscript"];
    delete env.ATOP_EXTRA_R_LIBS;
    delete env.ATOP_CPP_ENGINE_LIBRARY;
    env.ATOP_R_DYLD_LIBRARY_PATH = process.env.DYLD_LIBRARY_PATH || "";
    return {
      command: "/bin/sh",
      args: [path.join(launcherPath, "run-macos-r.sh"), root, ...runner, file],
      options: { cwd, env },
    };
  }
  const rHome = path.join(root, "runtime", "R");
  const library = path.join(rHome, "library");
  const cppRoot = app.isPackaged ? cwd : path.join(root, "analysis");
  const cppName = process.platform === "win32" ? "atop_permutation_engine.dll" : "atop_permutation_engine.so";
  Object.assign(env, {
    ATOP_RUNTIME_ROOT: root,
    ATOP_CPP_ENGINE_LIBRARY: path.join(cppRoot, "lib", cppName),
    R_HOME: rHome,
    R_LIBS: library,
    R_LIBS_USER: library,
    R_SHARE_DIR: path.join(rHome, "share"),
    R_INCLUDE_DIR: path.join(rHome, "include"),
    R_DOC_DIR: path.join(rHome, "doc"),
    PATH: [path.join(rHome, "bin"), process.env.PATH || ""].filter(Boolean).join(path.delimiter),
  });
  if (process.platform === "win32") {
    const system = process.env.SystemRoot;
    for (const key of Object.keys(env)) {
      if (/^(PATH$|R_|RTOOLS|RHOME$|RPROFILE|RENV_|PYTHON|CONDA|VIRTUAL_ENV|ATOP_|LC_|LANG$)/i.test(key)) delete env[key];
    }
    Object.assign(env, {
      ATOP_RUNTIME_ROOT: root, ATOP_ANALYSIS_ROOT: cwd,
      ATOP_CPP_ENGINE_LIBRARY: path.join(cppRoot, "lib", cppName),
      R_HOME: rHome, R_LIBS: library, R_LIBS_USER: library, R_LIBS_SITE: "",
      PATH: [path.join(rHome, "bin", "x64"), path.join(rHome, "bin"),
        path.join(system, "System32"), system].join(path.delimiter),
    });
    return {command: path.join(rHome, "bin", "Rscript.exe"),
      args: ["--vanilla", file], options: {cwd, env, windowsHide: true}};
  }
  return {
    command: app.isPackaged ? path.join(rHome, "bin", "Rscript.exe") : process.env.ATOP_RSCRIPT || "Rscript",
    args: ["--vanilla", file],
    options: { cwd, env },
  };
}

module.exports = { createWorkerLaunch };
