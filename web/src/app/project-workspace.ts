import type { AnalysisResponses, FileInspection, OpenProjectResult, ProcessResult, Project, ProjectFigure, ProjectWorkspace, RestoreProjectState, SavedHistoryEntry } from "@atop-screen/ipc-contracts";

import { plotSectionForType, type PlotSection } from "../domain/analysis-settings";
import { createRevisionGuard } from "../domain/revision-guard";

export type WorkspaceCheckpoints = Readonly<{ screen: boolean | null; pathway: boolean | null }>;

export type ActiveProjectWorkspace = Omit<ProjectWorkspace, keyof ProjectFigure | "figures"> & {
  project: Project;
  checkpoints: WorkspaceCheckpoints;
  figures: ProjectFigure[];
};

type WorkspaceScope = { isCurrent: () => boolean; canInteract: () => boolean };

export function createWorkspaceSelection(publishOpening: (projectId: string) => void) {
  const requests = createRevisionGuard();
  const displayed = createRevisionGuard();
  let openingProjectId = "";

  function setOpening(projectId: string) {
    openingProjectId = projectId;
    publishOpening(projectId);
  }

  function capture(): WorkspaceScope {
    const isCurrent = displayed.capture();
    return { isCurrent, canInteract: () => isCurrent() && !openingProjectId };
  }

  function beginOpen(projectId: string) {
    const isLatest = requests.begin();
    setOpening(projectId);
    const isCurrent = () => isLatest() && openingProjectId === projectId;
    return {
      isCurrent,
      commit() {
        if (!isCurrent()) return false;
        displayed.begin();
        return true;
      },
      finish() {
        if (isCurrent()) setOpening("");
      },
    };
  }

  function reset() {
    requests.begin();
    displayed.begin();
    setOpening("");
    return capture();
  }

  return { capture, captureIntent: requests.capture, beginOpen, reset };
}

export function emptyProjectWorkspace(project: Project, history: SavedHistoryEntry[] = []): ActiveProjectWorkspace {
  return {
    project,
    checkpoints: { screen: null, pathway: null },
    history,
    activeAnalysisId: null,
    activeGseaId: null,
    screenResultFile: null,
    gseaResultFile: null,
    screenPath: "",
    screenConfig: null,
    inspection: null,
    analysis: null,
    gsea: null,
    gseaRun: null,
    figures: [],
  };
}

export function figureSection(figure: ProjectFigure): PlotSection | undefined {
  return figure.visualization ? plotSectionForType(figure.visualization.plotType) : undefined;
}

export function restoreWorkspace(
  { project, workspace }: OpenProjectResult, checkpoints: WorkspaceCheckpoints,
): ActiveProjectWorkspace {
  const { figures, visualization, artifact, ...results } = workspace;
  const sections = new Set<PlotSection | undefined>();
  const selectedFigures = (figures ?? [{ visualization, artifact }]).filter(figure => {
    const section = figureSection(figure);
    if ((!figure.visualization && !figure.artifact) || sections.has(section)) return false;
    sections.add(section);
    return true;
  });
  return { ...results, project, checkpoints, figures: selectedFigures };
}

export function workspaceFigure(figures: ProjectFigure[], section?: PlotSection) {
  if (!section) return figures[0];
  const matching = figures.find(figure => figureSection(figure) === section);
  return matching ?? (figures[0]?.visualization === null ? figures[0] : undefined);
}

export function withWorkspaceFigure(workspace: ActiveProjectWorkspace, figure: ProjectFigure): ActiveProjectWorkspace {
  const section = figureSection(figure);
  return { ...workspace, figures: [figure, ...workspace.figures.filter(item => figureSection(item) !== section)] };
}

export function withComputedScreen(
  workspace: ActiveProjectWorkspace,
  analysis: ProcessResult,
  { sourcePath, inspection }: { sourcePath: string; inspection: FileInspection },
): ActiveProjectWorkspace {
  return {
    ...emptyProjectWorkspace(workspace.project, workspace.history),
    analysis,
    screenPath: sourcePath,
    inspection,
    checkpoints: { screen: true, pathway: false },
  };
}

export function requireSavedResultSource(
  workspace: ActiveProjectWorkspace,
  source: "screen" | "gsea",
) {
  const { project, activeAnalysisId: analysisId, screenResultFile, gseaResultFile } = workspace;
  if (!analysisId || !screenResultFile) throw new Error("Save the source analysis first.");
  const screen = { projectId: project.id, analysisId, screenResultFile };
  if (source === "screen") return screen;
  if (!gseaResultFile) throw new Error("Save the source GSEA results first.");
  return { ...screen, gseaResultFile };
}

const savedFileLabels = {
  inspection: "input preview", screen: "Screen results", screenSettings: "Screen settings", gsea: "GSEA results", figure: "figure metadata",
  gseaSettings: "GSEA settings", history: "project history",
} satisfies Record<NonNullable<OpenProjectResult["unavailableResults"]>[number], string>;

export async function resolveSelectedWorkspace(
  isCurrent: () => boolean,
  open: () => Promise<OpenProjectResult>,
  restore: (state: RestoreProjectState) => Promise<AnalysisResponses["restore_state"]>,
) {
  let opened = await open();
  if (!isCurrent()) return null;
  let restoreError: string | null = null;
  let checkpoints: WorkspaceCheckpoints = {
    screen: opened.restore.analysisStateRds ? null : false,
    pathway: opened.restore.gseaStateRds ? null : false,
  };
  try {
    const restored = await restore(opened.restore);
    checkpoints = { screen: restored.analysis, pathway: restored.gsea };
    const { analysis, gsea } = opened.workspace;
    const restoredAnalysis = restored.analysis && restored.pairedCountColumns && analysis
      ? { ...analysis, pairedCountColumns: restored.pairedCountColumns } : analysis;
    const restoredGsea = restored.gsea && restored.pathwayHighlights && gsea
      ? { ...gsea, pathwayHighlights: restored.pathwayHighlights } : gsea;
    if (restoredAnalysis !== analysis || restoredGsea !== gsea) {
      opened = { ...opened, workspace: { ...opened.workspace, analysis: restoredAnalysis, gsea: restoredGsea } };
    }
    const checkpointErrors = Array.from(new Set(Object.values(restored.checkpointErrors ?? {}))).join(" ");
    if (opened.workspace.gsea && !opened.workspace.screenResultFile) {
      restoreError = "Pathway results opened. The original analysis is unavailable.";
    } else if (checkpointErrors) {
      restoreError = checkpointErrors;
    } else if (opened.workspace.analysis && !restored.analysis) {
      restoreError = "Saved tables opened. The analysis state is unavailable.";
    } else if (opened.workspace.gsea && !restored.gsea) {
      restoreError = "Saved pathway tables opened. The GSEA state is unavailable.";
    }
  } catch (error) {
    restoreError = error instanceof Error ? error.message : String(error);
  }
  const unavailable = opened.unavailableResults?.map(result => savedFileLabels[result]);
  const issues = [restoreError, unavailable?.length ? `Saved files unavailable: ${unavailable.join(", ")}.` : null];
  return isCurrent() ? { opened, checkpoints, restoreError: issues.filter(Boolean).join(" ") || null } : null;
}

export function createProjectCatalog(read: () => Promise<Project[]>, publish: (projects: Project[]) => void) {
  const revision = createRevisionGuard();
  let projects: Project[] = [];

  async function refresh() {
    const isLatest = revision.begin();
    const listed = await read();
    if (isLatest()) {
      projects = listed;
      publish(projects);
    }
    return listed;
  }

  function removeCommitted(projectId: string) {
    revision.begin();
    projects = projects.filter(project => project.id !== projectId);
    publish(projects);
    return projects;
  }

  function refreshAfterChange() {
    void refresh().catch(error => console.warn("Could not refresh saved projects.", error));
  }

  return { refresh, refreshAfterChange, removeCommitted };
}

export type ProjectModal = { closing?: boolean } & (
  | { kind: "chooser"; trigger?: HTMLElement }
  | { kind: "library"; trigger: HTMLElement }
);

export function createProjectModalActions(
  refreshCatalog: () => Promise<Project[]>,
  update: (change: (current: ProjectModal | null) => ProjectModal | null) => void,
  reportError: (message: string) => void,
) {
  const revision = createRevisionGuard();

  function showChooser(trigger?: HTMLElement) {
    revision.begin();
    update(current => current?.kind === "chooser" ? current : { kind: "chooser", trigger });
  }

  async function showLibrary(trigger: HTMLElement) {
    const isLatest = revision.begin();
    try {
      await refreshCatalog();
      if (isLatest()) update(() => ({ kind: "library", trigger }));
    } catch (error) {
      if (isLatest()) {
        update(() => ({ kind: "library", trigger }));
        reportError(error instanceof Error ? error.message : String(error));
      }
    }
  }

  function dismiss(kind: ProjectModal["kind"]) {
    update(current => current?.kind === kind && !current.closing ? { ...current, closing: true } : current);
  }

  return { showChooser, showLibrary, dismiss };
}

type ProjectResultSave<T> = {
  persist: () => Promise<T>;
  apply: (result: T) => void;
  pending?: string;
  success: string;
  failure: string;
};

export function createProjectResultSaver(status: (message: string) => void, refreshCatalog: () => void) {
  return async function saveResult<T>(scope: WorkspaceScope, save: ProjectResultSave<T>) {
    if (scope.canInteract() && save.pending) status(save.pending);
    let result: T;
    try {
      result = await save.persist();
    } catch (error) {
      if (scope.canInteract()) status(`${save.failure}: ${error instanceof Error ? error.message : String(error)}`);
      return;
    }
    if (scope.isCurrent()) save.apply(result);
    if (scope.canInteract()) status(save.success);
    refreshCatalog();
  };
}
