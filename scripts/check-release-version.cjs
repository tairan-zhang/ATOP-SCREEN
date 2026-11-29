const fs = require("node:fs");
const path = require("node:path");

const root = path.resolve(__dirname, "..");
const read = file => fs.readFileSync(path.join(root, file), "utf8");
const json = file => JSON.parse(read(file));
const version = json("package.json").version;
const components = [
  ["VERSION", read("VERSION").trim()],
  ["analysis engine", /^Version: (.+)$/m.exec(read("packages/analysis-engine/DESCRIPTION"))?.[1]],
  ["renderer", json("web/package.json").version],
  ["IPC contracts", json("packages/ipc-contracts/package.json").version],
];
for (const file of ["package-lock.json", "web/package-lock.json"]) {
  const lock = json(file);
  components.push([file, lock.version], [`${file} root package`, lock.packages[""].version]);
}
for (const [component, actual] of components) {
  if (actual !== version) throw new Error(`${component} version ${actual} does not match ATOP-SCREEN ${version}.`);
}
