import { fileURLToPath } from "node:url";
import { build } from "vite";

const fromScript = relative => fileURLToPath(new URL(relative, import.meta.url));

// Sandboxed Electron may load its own API, so bundle the channel catalog into the preload.
await build({
  configFile: false,
  build: {
    outDir: fromScript("../../dist"),
    emptyOutDir: false,
    lib: {
      entry: fromScript("../../electron/preload/index.ts"),
      formats: ["cjs"],
      fileName: () => "preload.cjs",
    },
    rolldownOptions: { external: ["electron"] },
  },
});
