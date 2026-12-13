import { type CSSProperties, useCallback, useEffect, useLayoutEffect, useRef, useState } from "react";
import { useContentChange } from "./use-content-change";
import { SidebarInset, SidebarProvider } from "../../vendor/glisse/sidebar";
import { WorkspaceResizeHandle } from "../workspace-resize";
import { ParameterPane } from "../components/ParameterPane";
import { DataTable, FindRowsButton } from "../components/DataTable";
import { Icon } from "../components/Icon";
import type { AnalysisProgress, Artifact, FileInspection, GseaResult, GseaRunSettings, HistoryEntry, OpenProjectResult, ProcessResult, Project, ProjectSelection, SavedHistoryEntry, View, VisualizationResult } from "@atop-screen/ipc-contracts";
import { desktopApi } from "../services/desktop-api";
import { checkpointForAnalysisRequest, createAnalysisOperation, type RunAnalysisOperation, type ScopedAnalysisRequest } from "../domain/analysis-operation";
import { plotSectionForType, type PlotSection } from "../domain/analysis-settings";
import { useResponsivePanels } from "./use-responsive-panels";
import { defaultProject, storageKeys } from "../domain/storage";
import { createRevisionGuard } from "../domain/revision-guard";
import { preferredTheme, observeTheme, applyMacAppearance } from "./appearance";
import { ArtifactPanel } from "../components/ArtifactPanel";
import { ProjectDialog, type ProjectDraft } from "../components/ProjectDialog";
import { ProjectWelcome } from "../components/ProjectWelcome";
import { ProjectLibrary } from "../components/ProjectLibrary";
import { Sidebar } from "../components/Sidebar";
import { WorkspaceTitlebar } from "../components/WorkspaceTitlebar";
import { AnalysisView, type AnalysisRunMetadata } from "../features/analysis/AnalysisView";
import { applyInspectedMatrix, createScreenDraft, type ScreenDraft } from "../features/analysis/screenForm";
import { GseaResultsView, GseaView } from "../features/gsea/GseaView";
import { createGseaDraft, selectGseaInput, type GseaDraft } from "../features/gsea/gseaForm";
import { HomeView } from "../features/home/HomeView";
import { ResultsView } from "../features/results/ResultsView";
import { defaultNcsView, type NcsView } from "../features/results/ncs/spec";
import { SettingsView } from "../features/settings/SettingsView";
import { VisualizationView } from "../features/visualization/VisualizationView";
import { createPlotDraft, type PlotDraft } from "../features/visualization/plotForm";
import { createProjectCatalog, createProjectModalActions, createProjectResultSaver, createWorkspaceSelection, emptyProjectWorkspace, figureSection, requireSavedResultSource, resolveSelectedWorkspace, restoreWorkspace, withComputedScreen, withWorkspaceFigure, workspaceFigure, type ActiveProjectWorkspace, type ProjectModal, type WorkspaceCheckpoints } from "./project-workspace";
import { completeAnalysisPage, navigatePage, type WorkbenchPage } from "./workbench-page";

const pageTitles: Record<View, string> = {
  home: "Home", analysis: "Analyze Counts", gsea: "Enrich Pathways", gseaResults: "Pathway Results",
  visualize: "Visualization", results: "Screen Results", settings: "Settings",
};
const plotTitles: Record<PlotSection, string> = {gene: "Gene plots", sgrna: "sgRNA plots", pathway: "Pathway plots"};
const analysisRequiredViews = new Set<View>(["gsea", "visualize", "results"]);

function newHistoryEntry(label: string, detail: string, view: View): HistoryEntry {
  return { id: `${Date.now()}-${Math.random().toString(36).slice(2, 7)}`, label, detail, view, createdAt: new Date().toISOString() };
}

function focusWorkspaceControl(id: string) {
  const trigger = document.querySelector<HTMLElement>(`button[aria-controls="${id}"]`);
  (trigger ?? document.getElementById("workspace-content"))?.focus({ preventScroll: true });
}

export function AtopWorkbench() {
  const [page, setPage] = useState<WorkbenchPage>({ view: "analysis", plotSection: "gene", artifactOpen: false });
  const { view, plotSection, artifactOpen } = page;
  const [theme, setTheme] = useState(preferredTheme);
  const [workspace, setWorkspace] = useState(() => emptyProjectWorkspace(defaultProject));
  const { project, checkpoints, history, screenPath, screenConfig, activeAnalysisId, activeGseaId,
    inspection, analysis, gsea, gseaRun, figures } = workspace;
  const sectionFigure = workspaceFigure(figures, plotSection);
  const [screenDraft, setScreenDraft] = useState<ScreenDraft | null>(null);
  const [screenFileState, setScreenFileState] = useState<{ reading: boolean; error: string }>({ reading: false, error: "" });
  const [screenSelection] = useState(createRevisionGuard);
  const draft = screenDraft ?? createScreenDraft(screenPath, inspection, {
    config: screenConfig, parameters: analysis?.summary.parameters,
  });
  const [gseaDraft, setGseaDraft] = useState<GseaDraft | null>(null);
  const pathwayDraft = gseaDraft ?? createGseaDraft(gseaRun, gsea?.parameters?.gmt_sha256);
  const [gseaSelection] = useState(createRevisionGuard);
  const isCurrentGseaDraft = gseaSelection.capture();

  const [projects, setProjects] = useState<Project[]>([]);
  const [openError, setOpenError] = useState("");
  const [openingProjectId, setOpeningProjectId] = useState("");
  const [analysisOperationBusy, setAnalysisOperationBusy] = useState(false);
  const [runOperation] = useState(() => createAnalysisOperation(setAnalysisOperationBusy));
  const progressCounter = useRef(0);
  const progressScope = useRef<{ token: string; isCurrent: () => boolean } | null>(null);
  const [selection] = useState(() => createWorkspaceSelection(setOpeningProjectId));
  const workspaceScope = selection.capture();
  const { isCurrent: isCurrentWorkspace, canInteract } = workspaceScope;
  const [libraryExpansion, setLibraryExpansion] = useState(() => new Map<string, boolean>());
  const [projectModal, setProjectModal] = useState<ProjectModal | null>(null);
  const [resultTab, setResultTab] = useState("genes");
  const [ncsChart, setNcsChart] = useState<NcsView>(defaultNcsView);
  const [plotDrafts, setPlotDrafts] = useState<Partial<Record<PlotSection, PlotDraft>>>({});
  const plotDraft = plotDrafts[plotSection] ?? createPlotDraft(plotSection, sectionFigure?.visualization ?? null);
  const [progress, setProgress] = useState("");
  const lastOperationMessage = useRef("");
  const [catalog] = useState(() => createProjectCatalog(
    () => desktopApi.isDesktop() ? desktopApi.projects.list() : Promise.resolve([]),
    setProjects,
  ));
  const { refresh: refreshProjects } = catalog;
  const [saveProjectResult] = useState(() => createProjectResultSaver(setProgress, catalog.refreshAfterChange));
  const [{ showChooser, showLibrary, dismiss }] = useState(() =>
    createProjectModalActions(refreshProjects, setProjectModal, setOpenError));
  // Keep the native modal focus boundary intact until Glisse has played its
  // reverse spring. A cancelled system folder picker has no dialog to await.
  const sheetRef = useRef<HTMLDialogElement>(null);
  useLayoutEffect(() => {
    if (!projectModal?.closing) return;
    const finish = () => setProjectModal(current => current === projectModal ? null : current);
    const dialog = sheetRef.current;
    if (!dialog?.open) return finish();
    dialog.addEventListener("close", finish, { once: true });
    return () => dialog.removeEventListener("close", finish);
  }, [projectModal]);
  const modalTrigger = projectModal?.trigger;
  useEffect(() => {
    if (!projectModal) setOpenError("");
  }, [projectModal, openError]);

  useEffect(() => {
    if (!modalTrigger) return;
    return () => {
      window.requestAnimationFrame(() => {
        if (modalTrigger.isConnected && !modalTrigger.closest("[inert]") && !document.querySelector("dialog[open]")) {
          modalTrigger.focus({ preventScroll: true });
        }
      });
    };
  }, [modalTrigger]);

  useEffect(() => observeTheme(theme), [theme]);
  useEffect(() => {
    try {
      window.localStorage.removeItem(storageKeys.project);
      window.localStorage.removeItem(storageKeys.history);
    } catch {
      // Project state is read from the selected folder, never browser storage.
    }
  }, []);

  useEffect(() => {
    let timer: number | null = null;
    let pending: AnalysisProgress | undefined;
    function isActive(event: AnalysisProgress) {
      const scope = progressScope.current;
      return scope !== null && scope.token === event.progressToken && scope.isCurrent();
    }
    const flush = () => {
      timer = null;
      if (pending?.message && isActive(pending)) setProgress(pending.message);
      pending = undefined;
    };
    const unsubscribe = desktopApi.subscribeProgress((event) => {
      if (!event.message || !isActive(event)) return;
      pending = event;
      if (timer === null) timer = window.setTimeout(flush, 120);
    });
    return () => {
      unsubscribe();
      if (timer !== null) window.clearTimeout(timer);
    };
  }, []);

  const updateWorkspace = useCallback((patch: Partial<ActiveProjectWorkspace>) => {
    setWorkspace((current) => ({ ...current, ...patch }));
  }, []);

  const applyWorkspace = useCallback((
    opened: OpenProjectResult, restoredCheckpoints: WorkspaceCheckpoints, targetView?: View,
  ) => {
    setResultTab("genes");
    setNcsChart("density");
    setWorkspace(restoreWorkspace(opened, restoredCheckpoints));
    setScreenDraft(null);
    setScreenFileState({ reading: false, error: "" });
    setGseaDraft(null);
    setPlotDrafts({});
    setPage(current => navigatePage(current, targetView ?? (opened.workspace.analysis ? "results" : "analysis")));
  }, []);

  const openSavedProject = useCallback(async (
    projectId: string, closeLibrary = true, projectSelection?: ProjectSelection, targetView?: View,
  ) => {
    if (!desktopApi.isDesktop()) return;
    setOpenError("");
    const opening = selection.beginOpen(projectId);
    setProgress("Opening project…");
    try {
      const resolved = await resolveSelectedWorkspace(
        opening.isCurrent,
        () => desktopApi.projects.open(projectId, projectSelection),
        parameters => desktopApi.request({
          command: "restore_state", parameters: {
            ...parameters, reportCheckpointErrors: true, reportPairedCountColumns: true, reportPathwayHighlights: true,
          },
        }),
      );
      if (!resolved || !opening.commit()) return;
      applyWorkspace(resolved.opened, resolved.checkpoints, targetView);
      if (closeLibrary) dismiss("library");
      setProgress(resolved.restoreError ?? "Project opened.");
    } catch (error) {
      if (opening.isCurrent()) {
        const message = error instanceof Error ? error.message : String(error);
        setOpenError(message);
        setProgress(message);
      }
    } finally {
      opening.finish();
    }
  }, [applyWorkspace, dismiss, selection]);

  useEffect(() => {
    if (!desktopApi.isDesktop()) return;
    let cancelled = false;
    const isCurrent = selection.captureIntent();
    void (async () => {
      try {
        const savedProjects = await refreshProjects();
        if (cancelled || !isCurrent()) return;
        const remembered = savedProjects.find((candidate) => candidate.id === project.id);
        if (remembered) return void await openSavedProject(remembered.id, false);
        if (savedProjects[0]) return void await openSavedProject(savedProjects[0].id, false);
        if (!cancelled) {
          setWorkspace(emptyProjectWorkspace(defaultProject));
          setPage(current => navigatePage(current, "home"));
          setProgress("Choose a project folder to begin");
        }
      } catch (error) { if (!cancelled && isCurrent()) setProgress(error instanceof Error ? error.message : String(error)); }
    })();
    return () => { cancelled = true; };
    // Initial desktop workspace resolution intentionally runs only once.
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, []);

  const navigate = useCallback((nextView: View, section?: PlotSection) => {
    if (nextView === "analysis" && desktopApi.isDesktop() && !project.workspacePath) {
      showChooser(document.activeElement instanceof HTMLElement ? document.activeElement : undefined);
      return;
    }
    if (analysisRequiredViews.has(nextView) && !analysis) { setProgress("Complete a screen analysis first."); return; }
    // Clear a finished page action, never a running job or a project/save warning.
    if (!analysisOperationBusy && lastOperationMessage.current) {
      const previous = lastOperationMessage.current;
      setProgress(current => current === previous ? "" : current);
    }
    setPage(current => navigatePage(current, nextView, section));
  }, [analysis, analysisOperationBusy, project.workspacePath, showChooser]);

  const resetWorkspace = useCallback((nextProject: Project, retainedHistory?: SavedHistoryEntry[]) => {
    const scope = selection.reset();
    setWorkspace(emptyProjectWorkspace(nextProject, retainedHistory));
    setScreenDraft(null);
    setGseaDraft(null);
    setPlotDrafts({});
    setScreenFileState({ reading: false, error: "" });
    setPage(current => navigatePage(current, "analysis", "gene"));
    if (desktopApi.isDesktop()) {
      void desktopApi.request({ command: "restore_state", parameters: { analysisStateRds: null, gseaStateRds: null } })
        .catch(error => { if (scope.canInteract()) setProgress(error instanceof Error ? error.message : String(error)); });
    }
  }, [selection]);

  const startNewAnalysis = useCallback(() => {
    if (!project.workspacePath) {
      showChooser();
      setProgress("Choose a project folder to begin");
      return;
    }
    resetWorkspace(project, history);
    setProgress("New analysis ready.");
  }, [project, history, resetWorkspace, showChooser]);

  async function createProject({ name, rootPath, expectedProjectId }: ProjectDraft) {
    if (!rootPath) throw new Error("Choose a project folder.");
    if (desktopApi.isDesktop()) {
      const isRequested = selection.captureIntent();
      const created = await desktopApi.projects.create({ name, folderPath: rootPath, expectedProjectId });
      if (!isRequested()) {
        catalog.refreshAfterChange();
        return;
      }
      dismiss("chooser");
      await openSavedProject(created.id, false);
      return;
    }
    const now = new Date().toISOString();
    resetWorkspace({
      ...defaultProject, id: `project-${Date.now()}`, name, rootPath, workspacePath: rootPath,
      createdAt: now, updatedAt: now,
    });
    dismiss("chooser");
    setProgress("Project ready.");
  }

  function changeScreenDraft(update: (draft: ScreenDraft) => ScreenDraft) {
    if (canInteract()) setScreenDraft(current => update(current ?? draft));
  }

  const inspectScreenFile = useCallback(async (
    path: string, apply: (inspection: FileInspection) => void, expectedInputSha256?: string,
  ) => {
    const scope = selection.capture();
    if (!scope.canInteract()) return;
    const isLatest = screenSelection.begin();
    const canPublish = () => scope.isCurrent() && isLatest();
    setScreenFileState({ reading: true, error: "" });
    setProgress("Reading file…");
    try {
      const inspected = await desktopApi.request({ command: "inspect_file", path, expectedInputSha256 });
      if (!canPublish()) return;
      apply(inspected);
      setScreenFileState({ reading: false, error: "" });
      if (scope.canInteract()) setProgress(`Loaded ${inspected.fileName} · ${inspected.columns.length} ${inspected.columns.length === 1 ? "column" : "columns"}`);
    } catch (error) {
      if (!canPublish()) return;
      setScreenFileState({ reading: false, error: error instanceof Error ? error.message : String(error) });
      if (scope.canInteract()) setProgress("Couldn’t read the file.");
    }
  }, [screenSelection, selection]);

  function inspectScreenMatrix(path: string) {
    if (!canInteract()) return Promise.resolve();
    setPage(current => current === page && current.artifactOpen ? { ...current, artifactOpen: false } : current);
    return inspectScreenFile(path, inspected =>
      setScreenDraft(current => applyInspectedMatrix(current ?? draft, path, inspected)));
  }

  const recoverInspection = view === "analysis" && !inspection && !screenDraft && analysis && workspace.screenResultFile;
  const savedInputChecksum = draft.expectedInputSha256;
  useEffect(() => {
    if (!recoverInspection || !screenPath || openingProjectId) return;
    void inspectScreenFile(screenPath, inspected => updateWorkspace({ inspection: inspected }), savedInputChecksum);
  }, [recoverInspection, screenPath, openingProjectId, inspectScreenFile, updateWorkspace, savedInputChecksum]);

  async function handleAnalysis(result: ProcessResult, metadata: AnalysisRunMetadata) {
    const { inputPreview, ...computedAnalysis } = result;
    const computedInspection = inputPreview ? { ...metadata.inspection, ...inputPreview } : metadata.inspection;
    const computedDraft = inputPreview && screenDraft ? { ...screenDraft, inspection: computedInspection } : screenDraft;
    const historyEntry = newHistoryEntry("Screen analysis", `${result.summary.geneRows.toLocaleString()} gene rows`, "results");
    if (isCurrentWorkspace()) {
      setResultTab("genes");
      setNcsChart("density");
      setWorkspace(current => withComputedScreen(current, computedAnalysis, {
        sourcePath: metadata.sourcePath, inspection: computedInspection,
      }));
      setScreenDraft(current => current === screenDraft ? computedDraft : current);
      screenSelection.begin();
      gseaSelection.begin();
      setGseaDraft(null);
      setPlotDrafts({});
      setScreenFileState({ reading: false, error: "" });
      setPage(current => completeAnalysisPage(current, page, "results"));
    }
    if (!desktopApi.isDesktop() || !project.workspacePath) {
      if (!isCurrentWorkspace()) return;
      setScreenDraft(null);
      const now = new Date().toISOString();
      setWorkspace((current) => ({
        ...current,
        project: { ...current.project, status: "completed", analysisCount: current.project.analysisCount + 1, updatedAt: now, completedAt: now },
      }));
      return;
    }
    await saveProjectResult(workspaceScope, {
      pending: "Saving analysis…",
      persist: () => desktopApi.projects.saveAnalysis({
        projectId: project.id, sourcePath: metadata.sourcePath,
        inspection: inputPreview ? undefined : computedInspection, analysis: result, analysisName: metadata.analysisName,
        config: metadata.config, historyEntry,
      }),
      apply: saved => {
        updateWorkspace({
          project: saved.project,
          analysis: saved.analysis,
          inspection: saved.inspection,
          screenPath: saved.screenPath,
          screenConfig: saved.screenConfig,
          activeAnalysisId: saved.analysisId,
          screenResultFile: saved.screenResultFile,
          history: saved.history ?? history,
        });
        setScreenDraft(current => current === computedDraft ? null : current);
      },
      success: "Analysis saved.",
      failure: "Analysis complete. Couldn’t save results",
    });
  }

  function changeGseaDraft(update: (draft: GseaDraft) => GseaDraft) {
    if (canInteract() && isCurrentGseaDraft()) {
      setGseaDraft(current => update(current ?? pathwayDraft));
    }
  }

  async function handleGsea(result: GseaResult, metadata: GseaRunSettings) {
    const historyEntry = newHistoryEntry("GSEA enrichment", `${result.positive.length + result.negative.length} pathway rows`, "gsea");
    if (isCurrentWorkspace()) {
      setWorkspace(current => ({
        ...current, gsea: result, activeGseaId: null, gseaResultFile: null,
        gseaRun: { ...metadata, config: result.parameters ?? metadata.config }, checkpoints: { screen: true, pathway: true },
        figures: current.figures.filter(figure => figureSection(figure) !== "pathway"),
      }));
      setPlotDrafts(current => ({ ...current, pathway: undefined }));
      gseaSelection.begin();
      setGseaDraft(null);
      setPage(current => completeAnalysisPage(current, page, "gseaResults"));
    }
    if (!desktopApi.isDesktop()) return;
    await saveProjectResult(workspaceScope, {
      pending: "Saving pathway results…",
      persist: () => desktopApi.projects.saveGsea({
        ...requireSavedResultSource(workspace, "screen"), gseaName: metadata.runName,
        gsea: result, gmtPath: metadata.gmtPath, config: metadata.config, historyEntry,
      }),
      apply: saved => {
        updateWorkspace({
          project: saved.project, gsea: saved.gsea, gseaRun: saved.gseaRun, activeAnalysisId: saved.analysisId,
          activeGseaId: saved.gseaId, gseaResultFile: saved.gseaResultFile, history: saved.history ?? history,
        });
        setGseaDraft(current => current?.gmtPath === metadata.gmtPath
          ? selectGseaInput(current, saved.gseaRun.gmtPath, saved.gsea.parameters?.gmt_sha256)
          : current);
      },
      success: "GSEA results saved.",
      failure: "GSEA complete. Couldn’t save results",
    });
  }

  function changePlotDraft(update: (draft: PlotDraft) => PlotDraft) {
    if (!canInteract()) return;
    setPlotDrafts(current => ({
      ...current,
      [plotSection]: update(current[plotSection] ?? plotDraft),
    }));
  }

  async function handleVisualization(result: VisualizationResult, nextArtifact: Artifact) {
    if (isCurrentWorkspace()) {
      setWorkspace(current => withWorkspaceFigure(current, { visualization: result, artifact: nextArtifact }));
    }
    if (!desktopApi.isDesktop()) return;
    const source = plotSectionForType(result.plotType) === "pathway" ? "gsea" : "screen";
    await saveProjectResult(workspaceScope, {
      persist: () => desktopApi.projects.saveVisualization({
        ...requireSavedResultSource(workspace, source),
        visualization: result, artifact: nextArtifact,
      }),
      apply: saved => setWorkspace(current => withWorkspaceFigure({ ...current, project: saved.project }, {
        visualization: saved.visualization, artifact: saved.artifact ?? nextArtifact,
      })),
      success: "Figure saved.",
      failure: "Figure created. Couldn’t save it",
    });
  }

  async function removeSavedProject(target: Project) {
    if (!await desktopApi.projects.delete(target.id)) throw new Error("Couldn’t remove the project from the list. Try again.");
    const remaining = catalog.removeCommitted(target.id);
    catalog.refreshAfterChange();
    if (!isCurrentWorkspace()) return;
    if (target.id !== project.id) {
      if (canInteract()) setProgress("Removed from the list. Files are unchanged.");
      return;
    }
    resetWorkspace(defaultProject);
    if (remaining[0]) {
      await openSavedProject(remaining[0].id, false);
    } else {
      dismiss("library");
      setPage(current => navigatePage(current, "home"));
      setProgress("Choose a project folder to begin");
    }
  }

  const runAnalysisOperation: RunAnalysisOperation = async operation => {
    if (!canInteract()) throw new Error("Wait for the selected project to open.");
    const request: ScopedAnalysisRequest = async payload => {
      const token = `analysis-${++progressCounter.current}`;
      progressScope.current = { token, isCurrent: canInteract };
      const checkpoint = checkpointForAnalysisRequest(payload, analysis, gsea);
      try {
        return await desktopApi.request({ ...payload, checkpoint, progressToken: token });
      } finally {
        progressScope.current = null;
      }
    };
    await runOperation(() => operation(request));
  };
  const onWorkspaceProgress = (message: string) => {
    if (!canInteract()) return;
    lastOperationMessage.current = message;
    setProgress(message);
  };
  const { sidebarWidth, saveSidebarWidth, narrow, sidebarCollapsed, changeSidebar, inspectorHidden, changeInspector, resetInspector, floating } =
    useResponsivePanels(view, plotSection);
  const importing = view === "analysis" && !draft.inspection;
  const inspectorScrollPending = useRef(false);
  useLayoutEffect(() => {
    document.getElementById("workspace-content")?.scrollTo(0, 0);
    inspectorScrollPending.current = true;
    resetInspector();
  }, [view, plotSection, project.id, activeAnalysisId, activeGseaId, importing, resetInspector]);
  // A hidden pane has no scroll box. Reset it after reveal, but keep the
  // scroll position when the same inspector is toggled off and back on.
  useLayoutEffect(() => {
    if (!inspectorHidden && inspectorScrollPending.current) {
      document.querySelector("#parameter-pane .parameter-scroll")?.scrollTo(0, 0);
      inspectorScrollPending.current = false;
    }
  });
  const pathwayModule = view === "gsea" || view === "gseaResults";
  const analysisName = project.analyses?.find(item => item.id === activeAnalysisId)?.name ?? project.name;
  const noProject = desktopApi.isDesktop() && !project.workspacePath;
  const needsProject = noProject && view !== "settings";
  const parameters = needsProject ? null : view === "analysis" ? (
    <AnalysisView key={project.id + (activeAnalysisId ?? "new")} draft={draft} onDraftChange={changeScreenDraft}
      onAnalysis={handleAnalysis} runOperation={runAnalysisOperation} operationBusy={analysisOperationBusy}
      onInspect={inspectScreenMatrix} inspecting={screenFileState.reading} inspectionError={screenFileState.error}
      onProgress={onWorkspaceProgress} projectName={analysisName}/>
  ) : pathwayModule ? (
    <GseaView key={project.id + activeAnalysisId + activeGseaId} analysis={analysis} screenCheckpointMissing={checkpoints.screen === false} draft={pathwayDraft} onDraftChange={changeGseaDraft}
      onGsea={handleGsea} runOperation={runAnalysisOperation} operationBusy={analysisOperationBusy} onProgress={onWorkspaceProgress}/>
  ) : view === "visualize" ? (
    <VisualizationView key={plotSection} analysis={analysis} gsea={gsea}
      screenCheckpointMissing={checkpoints.screen === false} pathwayCheckpointMissing={checkpoints.pathway === false}
      draft={plotDraft} onDraftChange={changePlotDraft}
      onRenderStart={() => {
        if (canInteract()) setPage(current => current === page ? { ...current, artifactOpen: true } : current);
      }}
      onProgress={onWorkspaceProgress} onVisualization={handleVisualization} runOperation={runAnalysisOperation} operationBusy={analysisOperationBusy} plotSection={plotSection}/>
  ) : null;

  const hasInspector = Boolean(parameters) && !importing;
  const toggleInspector = useCallback(() => {
    if (document.activeElement?.closest("#parameter-pane")) {
      focusWorkspaceControl("parameter-pane");
    }
    changeInspector(inspectorHidden);
  }, [changeInspector, inspectorHidden]);
  const previewFigure = view === "visualize" ? sectionFigure : workspaceFigure(figures);
  const previewAvailable = view === "visualize" || (!importing && view !== "home" && view !== "settings" && Boolean(previewFigure?.artifact));
  const contentRef = useContentChange<HTMLDivElement>(JSON.stringify([
    project.id, view, plotSection, resultTab, ncsChart, activeAnalysisId, activeGseaId,
    importing, artifactOpen && previewAvailable,
  ]));
  const toggleSidebar = useCallback(() => {
    if (document.activeElement?.closest(".workspace-sidebar")) {
      focusWorkspaceControl("workspace-project-sidebar");
    }
    changeSidebar(sidebarCollapsed);
  }, [changeSidebar, sidebarCollapsed]);
  const togglePreview = useCallback(() => {
    if (previewAvailable) setPage(current => ({ ...current, artifactOpen: !current.artifactOpen }));
  }, [previewAvailable]);
  const pageTitle = needsProject ? "Welcome" : view === "visualize" ? plotTitles[plotSection] : pageTitles[view];
  const canStart = !analysisOperationBusy && !openingProjectId && !screenFileState.reading;
  const [nativeToolbar, setNativeToolbar] = useState(false);
  useEffect(() => window.atop?.onAppearance(appearance => {
    applyMacAppearance(appearance);
    setNativeToolbar(appearance.native);
  }), []);
  const menuEnabled = !projectModal && !openingProjectId;
  useEffect(() => {
    document.title = nativeToolbar ? pageTitle : [noProject ? "" : project.name, pageTitle, "ATOP SCREEN"].filter(Boolean).join(" — ");
  }, [project.name, pageTitle, noProject, nativeToolbar]);
  useEffect(() => {
    if (!window.atop || !["darwin", "win32"].includes(window.atop.platform)) return;
    window.atop.setWorkspaceMenu({
      canStart, project: project.workspacePath ? project.name : "", theme,
      table: !!document.querySelector(".find-rows"),
      enabled: menuEnabled, welcome: needsProject, sidebarAvailable: !noProject, sidebar: !noProject && !sidebarCollapsed, preview: artifactOpen, previewAvailable,
      inspectorAvailable: hasInspector, inspector: !inspectorHidden,
      analysis: Boolean(analysis), gsea: Boolean(gsea),
    });
    return window.atop.onWorkspaceCommand(command => {
      if (!menuEnabled || document.querySelector("dialog[open]")) return;
      const trigger = document.activeElement instanceof HTMLElement ? document.activeElement : document.body;
      switch (command) {
        case "find":
          if (floating && hasInspector && !inspectorHidden) changeInspector(false);
          document.querySelector<HTMLButtonElement>(".find-rows")?.click();
          return;
        case "new": if (canStart) startNewAnalysis(); return;
        case "sidebar": return toggleSidebar();
        case "inspector": if (hasInspector) toggleInspector(); return;
        case "preview": return togglePreview();
        case "folder": return showChooser(trigger);
        case "library": return void showLibrary(trigger);
        case "gseaResults": if (!gsea) return;
      }
      navigate(command);
    });
  }, [view, resultTab, draft.inspection, menuEnabled, noProject, needsProject, project.name, project.workspacePath, canStart, startNewAnalysis, theme, sidebarCollapsed, artifactOpen, previewAvailable, analysis, gsea, navigate,
    toggleSidebar, togglePreview, showChooser, showLibrary, hasInspector, inspectorHidden, toggleInspector, floating, changeInspector]);
  let content;
  if (needsProject) {
    content = <ProjectWelcome onChoose={showChooser} onLibrary={trigger => void showLibrary(trigger)}/>;
  } else if (importing) {
    content = parameters;
  } else if (artifactOpen && previewAvailable) {
    content = <ArtifactPanel artifact={previewFigure?.artifact ?? null} projectName={project.name} projectPath={project.workspacePath}/>;
  } else if (view === "home") {
    content = <HomeView project={project} onOpen={(analysisId, gseaId) => void openSavedProject(project.id, false, {analysisId, gseaId}, gseaId ? "gseaResults" : "results")} analysisReady={Boolean(analysis)} onNavigate={navigate}/>;
  } else if (view === "settings") {
    content = <SettingsView onManage={trigger => void showLibrary(trigger)} setTheme={setTheme} theme={theme}/>;
  } else if (view === "results") {
    content = <ResultsView analysis={analysis} tab={resultTab} chart={ncsChart} onTab={setResultTab} onChart={setNcsChart}/>;
  } else if (pathwayModule) {
    content = <GseaResultsView gsea={gsea}/>;
  } else if (view === "analysis" && draft.inspection) {
    content = <section className="input-preview"><header className="canvas-heading"><Icon name="database"/><h2>Input preview</h2><span title={draft.inspection.fileName}>{draft.inspection.fileName}</span>{draft.inspection.preview.length > 0 && <FindRowsButton/>}</header><DataTable label="Input preview" rows={draft.inspection.preview} empty="No preview rows."/></section>;
  } else {
    content = <div className="output-empty">
      <Icon name="image" size={40}/>
      <h2>Figure preview hidden</h2>
      <button type="button" onClick={togglePreview}>Show Figure Preview</button>
    </div>;
  }

  return <SidebarProvider className="product-shell" breakpoint={0} shortcut={["darwin", "win32"].includes(desktopApi.platform() ?? "") ? false : "b"}
    style={{ "--sidebar-width": sidebarWidth == null ? undefined : sidebarWidth + "px" } as CSSProperties}
    open={!sidebarCollapsed} onOpenChange={changeSidebar}>
      <div className="workspace-backdrop" data-glisse-backdrop="" aria-hidden="true"/>
      {!noProject && <Sidebar open={!sidebarCollapsed} project={project} activeAnalysisId={activeAnalysisId} activeGseaId={activeGseaId} analysis={analysis} gsea={gsea} view={view} plotSection={plotSection}
        onNavigate={navigate} onOpenLibrary={trigger => void showLibrary(trigger)}
        onOpenAnalysis={analysisId => void openSavedProject(project.id, false, {analysisId}, "results")}
        onOpenGsea={(analysisId,gseaId) => void openSavedProject(project.id, false, {analysisId,gseaId}, "gseaResults")}/>}
      <SidebarInset className="workspace-frame" data-sidebar-hidden={sidebarCollapsed || undefined}>
        {nativeToolbar ? <h1 className="sr-only">{pageTitle}</h1> : noProject ? <header className="welcome-toolbar">
          {needsProject ?
            <button type="button" title="Settings…" aria-label="Settings" onClick={() => navigate("settings")}><Icon name="settings" size={18}/></button> :
            <button type="button" title="Back to Welcome" aria-label="Back to Welcome" onClick={() => navigate("home")}><Icon name="arrowLeft" size={18}/></button>}
        </header> : <WorkspaceTitlebar canStart={canStart} onChoose={showChooser} onNew={startNewAnalysis} projectName={project.workspacePath ? project.name : ""} pageTitle={pageTitle} sidebarOpen={!sidebarCollapsed} previewOpen={artifactOpen}
          inspectorOpen={!inspectorHidden} onToggleInspector={hasInspector ? toggleInspector : undefined}
          onToggleSidebar={toggleSidebar} onTogglePreview={previewAvailable ? togglePreview : undefined} />}
        <div className="product-surface">
          <div className="workspace-main" inert={Boolean(openingProjectId)}
            onFocusCapture={() => {
              if (floating && hasInspector && !inspectorHidden) changeInspector(false);
            }}>
            <div ref={contentRef} id="workspace-content" className="result-canvas" tabIndex={-1} role="region" aria-label={artifactOpen && previewAvailable ? "Figure" : pageTitle}>{content}</div>
          </div>
          {hasInspector && <ParameterPane floating={floating} onDismiss={toggleInspector} hidden={inspectorHidden} inert={Boolean(openingProjectId)}>{parameters}</ParameterPane>}
        </div>
        {view !== "settings" && progress && progress !== "Choose a project folder to begin" && progress !== "Project opened." &&
          <footer role="status" className="screen-status" title={progress}>{progress}</footer>}
      </SidebarInset>
      {!noProject && !sidebarCollapsed && !narrow &&
        <WorkspaceResizeHandle label="Resize sidebar" controls="workspace-project-sidebar" edge="right"
          className="navigation-resize" variable="--sidebar-width" styleOwner=".product-shell"
          target={() => document.querySelector<HTMLElement>(".workspace-sidebar")}
          limits={() => ({min: 202, max: Math.min(360, window.innerWidth - 780)})}
          onCommit={saveSidebarWidth} onReset={() => saveSidebarWidth(null)}/>}

      {projectModal?.kind === "chooser" && <ProjectDialog sheetRef={sheetRef} closing={projectModal.closing} onClose={() => dismiss("chooser")} onCreate={createProject}/>}
      {projectModal?.kind === "library" && <ProjectLibrary sheetRef={sheetRef} closing={projectModal.closing} openingId={openingProjectId} openError={openError} onClose={() => dismiss("library")} onChoose={() => showChooser(projectModal.trigger)}
        currentId={project.id} expansion={libraryExpansion} onClearError={() => setOpenError("")}
        onExpand={(key, expanded) => setLibraryExpansion(current => new Map(current).set(key, expanded))}
        onRemove={removeSavedProject} onOpen={(target, selected) => void openSavedProject(target.id, true, selected,
          selected?.gseaId ? "gseaResults" : selected?.analysisId ? "results" : undefined)}
        projects={projects}/>}
  </SidebarProvider>;
}
