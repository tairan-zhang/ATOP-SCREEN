import { defineConfig } from "vite";
import tailwindcss from "@tailwindcss/vite";
import { fileURLToPath } from "node:url";

export default defineConfig({
  base: "./",
  plugins: [tailwindcss()],
  resolve: { alias: {
    "@": fileURLToPath(new URL("./src", import.meta.url)),
  } },
  server: {
    host: "127.0.0.1",
    port: 5173,
    strictPort: true,
    fs: {
      allow: [
        fileURLToPath(new URL(".", import.meta.url)),
        fileURLToPath(new URL("../packages/analysis-engine/inst/worker/request-defaults.json", import.meta.url)),
        fileURLToPath(new URL("../packages/analysis-engine/inst/worker/figure-formats.json", import.meta.url)),
        fileURLToPath(new URL("../packages/analysis-engine/inst/worker/screen-matrix-formats.json", import.meta.url)),
      ],
    },
  },
  build: { outDir: "../dist", emptyOutDir: true, target: "chrome120" },
});
