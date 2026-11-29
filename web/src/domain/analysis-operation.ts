import type { AnalysisCommand, AnalysisRequest, AnalysisResponses, ProcessResult, RestoreProjectState } from "@atop-screen/ipc-contracts";
import { plotSectionForType, visualizationDefaults } from "./analysis-settings";

export type ScopedAnalysisRequest = <C extends AnalysisCommand>(payload: AnalysisRequest<C>) => Promise<AnalysisResponses[C]>;
export type RunAnalysisOperation = (operation: (request: ScopedAnalysisRequest) => Promise<void>) => Promise<void>;

type CheckpointResult = Pick<ProcessResult, "artifacts" | "checkpointId">;

export function checkpointForAnalysisRequest<C extends AnalysisCommand>(
  request: AnalysisRequest<C>, screen?: CheckpointResult | null, pathway?: CheckpointResult | null,
): RestoreProjectState | undefined {
  const analysisStateRds = screen?.artifacts?.analysisStateRds;
  if (!analysisStateRds || (request.command !== "gsea" && request.command !== "visualize")) return undefined;
  const plotType = request.parameters?.plotType ?? visualizationDefaults.plotType;
  const needsPathwayState = request.command === "visualize" && typeof plotType === "string"
    && plotSectionForType(plotType) === "pathway";
  const gseaStateRds = needsPathwayState ? pathway?.artifacts?.gseaStateRds ?? null : null;
  const checkpoint: RestoreProjectState = { analysisStateRds, gseaStateRds };
  if (screen?.checkpointId) checkpoint.analysisStateId = screen.checkpointId;
  if (gseaStateRds && pathway?.checkpointId) checkpoint.gseaStateId = pathway.checkpointId;
  return checkpoint;
}

/** A workspace's worker and saved results must advance together. */
export function createAnalysisOperation(onBusy: (busy: boolean) => void) {
  let running = false;
  return async (operation: () => Promise<void>) => {
    if (running) throw new Error("Wait for the current analysis operation to finish.");
    running = true;
    try {
      onBusy(true);
      await operation();
    } finally {
      running = false;
      onBusy(false);
    }
  };
}
