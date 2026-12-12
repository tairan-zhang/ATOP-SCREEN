const { existsSync, mkdirSync, rmSync } = require("node:fs");
const { dirname, join, resolve } = require("node:path");
const { execFileSync } = require("node:child_process");

if (process.platform === "darwin") {
  const root = resolve(__dirname, "..");
  const output = join(root, "dist/atop-toolbar.node");
  mkdirSync(dirname(output), { recursive: true });
  rmSync(output, { force: true });
  const include = resolve(dirname(process.execPath), "../include/node");
  if (!existsSync(join(include, "node_api.h"))) {
    console.warn("Missing Node-API headers. Using the built-in window toolbar.");
  } else try {
    execFileSync("xcrun", ["clang", "-fobjc-arc", "-bundle", "-undefined", "dynamic_lookup",
      "-mmacosx-version-min=14.0", "-I" + include, "-framework", "AppKit",
      join(root, "native/toolbar.m"), "-o", output], { stdio: "inherit" });
  } catch (error) {
    rmSync(output, { force: true });
    console.warn("AppKit toolbar unavailable. Using the built-in window toolbar.", error.message);
  }
}
