import type {
  AnalysisCommand,
  AnalysisProgress,
  AnalysisRequest,
  AnalysisResponses,
  FigureAssets,
  ProjectsApi,
} from "@atop-screen/ipc-contracts";

function requestAnalysis<C extends AnalysisCommand>(payload: AnalysisRequest<C>): Promise<AnalysisResponses[C]>;
async function requestAnalysis(payload: AnalysisRequest): Promise<AnalysisResponses[AnalysisCommand]> {
  if (window.atop) return window.atop.analysis.start(payload);
  if (payload.command === "health") {
    return {
      status: "browser",
      rVersion: "Open the Electron desktop shell to connect the R runtime",
      loadedModules: [],
      functions: {},
      packages: {},
    };
  }
  throw new Error("The ATOP analysis runtime is available from the Electron desktop shell.");
}

export const desktopApi = {
  isDesktop() {
    return Boolean(window.atop?.isDesktop);
  },

  platform() {
    return window.atop?.platform;
  },

  async pickScreenFile() {
    return window.atop?.files.chooseInputFile() ?? null;
  },

  async pickGmtFile() {
    return window.atop?.files.chooseGmtFile() ?? null;
  },

  async pickDirectory() {
    return window.atop?.files.chooseDirectory() ?? null;
  },

  async readAssetDataUrl(filePath: string) {
    if (!window.atop) throw new Error("Preview files are available from the Electron desktop shell.");
    return window.atop.files.readAssetDataUrl(filePath);
  },

  async readAssetBytes(filePath: string) {
    if (!window.atop) throw new Error("Preview files are available from the Electron desktop shell.");
    return window.atop.files.readAssetBytes(filePath);
  },

  async downloadAsset(filePath: string) {
    if (!window.atop) throw new Error("Figure downloads are available from the Electron desktop shell.");
    return window.atop.files.downloadAsset(filePath);
  },

  async downloadArtifacts(paths: FigureAssets, baseName: string, projectDirectory?: string) {
    if (!window.atop) throw new Error("Figure downloads are available from the Electron desktop shell.");
    return window.atop.files.downloadArtifacts(paths, baseName, projectDirectory);
  },

  request: requestAnalysis,

  subscribeProgress(listener: (progress: AnalysisProgress) => void) {
    return window.atop?.onProgress(listener) ?? (() => undefined);
  },

  projects: {
    async list() {
      return window.atop?.projects.list() ?? [];
    },
    async inspectFolder(folderPath) {
      if (!window.atop) throw new Error("Projects are saved by the Electron desktop shell.");
      return window.atop.projects.inspectFolder(folderPath);
    },
    async create(payload) {
      if (!window.atop) throw new Error("Projects are saved by the Electron desktop shell.");
      return window.atop.projects.create(payload);
    },
    async open(projectId, selection) {
      if (!window.atop) throw new Error("Projects are saved by the Electron desktop shell.");
      return window.atop.projects.open(projectId, selection);
    },
    async saveAnalysis(payload) {
      if (!window.atop) throw new Error("Projects are saved by the Electron desktop shell.");
      return window.atop.projects.saveAnalysis(payload);
    },
    async saveGsea(payload) {
      if (!window.atop) throw new Error("Projects are saved by the Electron desktop shell.");
      return window.atop.projects.saveGsea(payload);
    },
    async saveVisualization(payload) {
      if (!window.atop) throw new Error("Projects are saved by the Electron desktop shell.");
      return window.atop.projects.saveVisualization(payload);
    },
    async delete(projectId) {
      if (!window.atop) throw new Error("Projects are saved by the Electron desktop shell.");
      return window.atop.projects.delete(projectId);
    },
  } satisfies ProjectsApi,
};
