import type commands from "../../analysis-engine/inst/worker/commands.json";
import type figureFormats from "../../analysis-engine/inst/worker/figure-formats.json";

type AnalysisCatalog = typeof commands;
export type AnalysisCommand = keyof AnalysisCatalog;

type AnalysisRequestOptions = {
  progressToken?: string;
  checkpoint?: RestoreProjectState;
  parameters?: Record<string, unknown>;
};

type CommandInput<C extends AnalysisCommand> = AnalysisCatalog[C] extends { input: infer Input }
  ? Record<keyof Input, string>
  : unknown;

type CommandOptions<C extends AnalysisCommand> =
  (C extends "process_data" ? { allowMageckFailure?: boolean } : unknown) &
  (AnalysisCatalog[C] extends { input: unknown } ? { expectedInputSha256?: string } : unknown);

type AnalysisRequests = {
  [C in AnalysisCommand]: AnalysisRequestOptions & { command: C } & CommandInput<C> & CommandOptions<C>;
};

// The explicit discriminant lets the caller infer C and its response type.
export type AnalysisRequest<C extends AnalysisCommand = AnalysisCommand> =
  { command: C } & AnalysisRequests[C];

export type AnalysisProgress = {
  event?: "progress" | "ready";
  message?: string;
  progressToken?: string;
};

export type AnalysisTaskId = string;
export type FigureFormat = keyof typeof figureFormats;
export type FigureAssets = Partial<Record<FigureFormat, string>>;

export type WorkspaceCommand = View | "find" | "new" | "sidebar" | "inspector" | "preview" | "folder" | "library";
export type MacAppearance = { native: boolean; accent: string; transparent: boolean };
export type WorkspaceMenuState = {
  project: string;
  theme: "light" | "dark" | "system";
  canStart: boolean;
  enabled: boolean;
  sidebar: boolean;
  table: boolean;
  welcome: boolean;
  sidebarAvailable: boolean;
  inspectorAvailable: boolean;
  inspector: boolean;
  previewAvailable: boolean;
  preview: boolean;
  analysis: boolean;
  gsea: boolean;
};

export type AtopDesktopApi = {
  onAppearance: (listener: (appearance: MacAppearance) => void) => () => void;
  onWorkspaceCommand: (listener: (command: WorkspaceCommand) => void) => () => void;
  setWorkspaceMenu: (state: WorkspaceMenuState) => void;
  platform: string;
  isDesktop: boolean;
  files: {
    onDrop: (kind: "screen" | "gmt", listener: (file: string | null, error: string) => void) => () => void;
    chooseInputFile: () => Promise<string | null>;
    chooseGmtFile: () => Promise<string | null>;
    chooseDirectory: () => Promise<string | null>;
    readAssetDataUrl: (filePath: string) => Promise<string>;
    readAssetBytes: (filePath: string) => Promise<{ mimeType: string; bytes: Uint8Array }>;
    downloadAsset: (filePath: string) => Promise<string | null>;
    downloadArtifacts: (paths: FigureAssets, baseName: string, projectDirectory?: string) => Promise<string[]>;
  };
  analysis: {
    start: <C extends AnalysisCommand>(payload: AnalysisRequest<C>) => Promise<AnalysisResponses[C]>;
    cancel: (taskId: AnalysisTaskId) => Promise<boolean>;
  };
  projects: ProjectsApi;
  onProgress: (listener: (progress: AnalysisProgress) => void) => () => void;
};

export type FileInspection = {
  path: string;
  fileName: string;
  columns: string[];
  preview: Record<string, unknown>[];
  previewRows: number;
  fileSize: number;
};

export type PairedCountColumns = {
  columns: string[];
  defaultFirst: string | null;
  defaultSecond: string | null;
};

export type ProcessResult = {
  status: string;
  inputSnapshot?: string;
  inputPreview?: Omit<FileInspection, "path" | "fileName">;
  checkpointId?: string;
  pairedCountColumns?: PairedCountColumns;
  summary: {
    processedSgrnaRows: number;
    geneRows: number;
    filteredRows: number;
    parameters: Record<string, unknown>;
  };
  tables: {
    mageckGenes?: Record<string, unknown>[] | null;
    mageckGuides?: Record<string, unknown>[] | null;
    ncsExcluded?: Record<string, unknown>[] | null;
    ncsQc?: Record<string, unknown>[] | null;
    sgrna: Record<string, unknown>[];
    genes: Record<string, unknown>[];
    filtered: Record<string, unknown>[] | null;
  };
  artifacts?: AnalysisArtifacts;
};

export type PathwayHighlightOption = { pathwayId: string; genes: string[] };
export type PathwayHighlights = Record<"positive" | "negative", PathwayHighlightOption[]>;

export type GseaResult = {
  status: string;
  inputSnapshot?: string;
  checkpointId?: string;
  screenCheckpointId?: string;
  parameters?: Record<string, unknown>;
  positive: Record<string, unknown>[];
  negative: Record<string, unknown>[];
  pathwayHighlights?: PathwayHighlights;
  artifacts?: AnalysisArtifacts;
};

export type VisualizationResult = {
  status: string;
  plotType: string;
  title: string;
  screenCheckpointId?: string;
  gseaCheckpointId?: string;
  parameters?: Record<string, unknown>;
  assets: FigureAssets;
};

export type AnalysisArtifacts = {
  directory?: string;
  normalizedCountsRds?: string;
  analysisStateRds?: string;
  gseaPositiveRds?: string;
  gseaNegativeRds?: string;
  gseaStateRds?: string;
};

export type HealthResult = {
  status: string;
  rVersion: string;
  loadedModules: string[];
  functions: Record<string, boolean>;
  packages: Record<string, boolean>;
};

export type AnalysisResponses = {
  health: HealthResult;
  inspect_file: FileInspection;
  preview_ncs: { unfilteredGuides: number; retainedGuides: number; scoreableGenes: number; unfilteredGenes: number };
  process_data: ProcessResult;
  gsea: GseaResult;
  visualize: VisualizationResult;
  restore_state: {
    status: "restored";
    analysis: boolean;
    gsea: boolean;
    pairedCountColumns?: PairedCountColumns;
    pathwayHighlights?: PathwayHighlights;
    checkpointErrors?: Partial<Record<"analysisStateRds" | "gseaStateRds", string>>;
  };
};

export type View = "home" | "analysis" | "gsea" | "gseaResults" | "visualize" | "results" | "settings";

export type ProjectGseaRun = {
  runNumber: number;
  id: string;
  name: string;
  completedAt: string | null;
  pathwayRows: number;
};

export type ProjectAnalysis = {
  runNumber: number;
  id: string;
  name: string;
  completedAt: string | null;
  geneRows: number | null;
  gseaRuns: ProjectGseaRun[];
};

export type Project = {
  id: string;
  name: string;
  rootPath: string;
  workspacePath: string;
  engine: "atop";
  status: "draft" | "running" | "completed" | "failed" | "cancelled";
  inputFileName: string;
  createdAt: string;
  updatedAt: string;
  completedAt: string | null;
  analysisCount: number;
  analyses?: ProjectAnalysis[];
};

export type ProjectFolderInspection = {
  analysisCount: number;
  folderPath: string;
  hasOtherFiles: boolean;
  historyCount: number;
  name: string;
} & ({ existing: false } | { existing: true; project: Project });

/** Older workspaces can retain only the identity or include original metadata. */
export type SavedHistoryEntry = {
  id: string;
  [field: string]: unknown;
};

export type HistoryEntry = SavedHistoryEntry & {
  label: string;
  detail: string;
  view: View;
  createdAt: string;
};

export type Artifact = {
  id: string;
  title: string;
  downloadLabel?: string;
  paths: FigureAssets;
};

export type GseaRunSettings = { runName?: string; gmtPath: string; config: Record<string, unknown> };

export type ProjectFigure = {
  visualization: VisualizationResult | null;
  artifact: Artifact | null;
};

export type ProjectWorkspace = ProjectFigure & {
  activeAnalysisId: string | null;
  activeGseaId: string | null;
  screenResultFile: string | null;
  gseaResultFile: string | null;
  screenPath: string;
  screenConfig: Record<string, unknown> | null;
  inspection: FileInspection | null;
  analysis: ProcessResult | null;
  gsea: GseaResult | null;
  gseaRun: GseaRunSettings | null;
  figures?: ProjectFigure[];
  history: SavedHistoryEntry[];
};

export type RestoreProjectState = {
  analysisStateRds: string | null;
  gseaStateRds: string | null;
  analysisStateId?: string;
  gseaStateId?: string;
};

export type OpenProjectResult = {
  project: Project;
  unavailableResults?: ("inspection" | "screen" | "screenSettings" | "gsea" | "gseaSettings" | "figure" | "history")[];
  workspace: ProjectWorkspace;
  restore: RestoreProjectState;
};

export type ProjectSelection = { analysisId?: string; gseaId?: string };

export type CreateProjectRequest = { name?: string; folderPath: string; expectedProjectId?: string | null };

type SaveHistory = {
  /** Legacy newest-first list. The first entry is the new event for an existing history. */
  history?: SavedHistoryEntry[];
  historyEntry?: HistoryEntry;
};

export type SaveAnalysisRequest = SaveHistory & {
  projectId: string;
  analysisId?: string;
  sourcePath: string;
  inspection?: FileInspection | null;
  analysis: ProcessResult;
  analysisName?: string;
  config?: Record<string, unknown>;
};

export type SaveGseaRequest = SaveHistory & {
  projectId: string;
  analysisId?: string;
  gseaId?: string;
  screenResultFile?: string;
  gsea: GseaResult;
  gmtPath: string;
  gseaName?: string;
  config?: Record<string, unknown>;
};

export type SaveVisualizationRequest = {
  projectId: string;
  analysisId?: string;
  screenResultFile?: string;
  gseaResultFile?: string;
  visualization: VisualizationResult;
  artifact?: Artifact;
};

export type ProjectsApi = {
  list: () => Promise<Project[]>;
  inspectFolder: (folderPath: string) => Promise<ProjectFolderInspection>;
  create: (payload: CreateProjectRequest) => Promise<Project>;
  open: (projectId: string, selection?: ProjectSelection) => Promise<OpenProjectResult>;
  saveAnalysis: (payload: SaveAnalysisRequest) => Promise<{
    project: Project;
    analysisId: string;
    screenResultFile: string;
    screenPath: string;
    screenConfig: NonNullable<ProjectWorkspace["screenConfig"]>;
    analysis: ProcessResult;
    inspection: FileInspection | null;
    history?: SavedHistoryEntry[];
  }>;
  saveGsea: (payload: SaveGseaRequest) => Promise<{
    project: Project;
    analysisId: string;
    gseaId: string;
    gseaResultFile: string;
    gsea: GseaResult;
    gseaRun: GseaRunSettings;
    history?: SavedHistoryEntry[];
  }>;
  saveVisualization: (payload: SaveVisualizationRequest) => Promise<{
    project: Project;
    visualization: VisualizationResult;
    artifact: Artifact | null;
  }>;
  delete: (projectId: string) => Promise<boolean>;
};
