import type { View } from "@atop-screen/ipc-contracts";
import type { PlotSection } from "../domain/analysis-settings";

export type WorkbenchPage = Readonly<{
  view: View;
  plotSection: PlotSection;
  artifactOpen: boolean;
}>;

export function navigatePage(
  page: WorkbenchPage, view: View, plotSection = page.plotSection,
): WorkbenchPage {
  return { view, plotSection, artifactOpen: view === "visualize" };
}

export function completeAnalysisPage(
  current: WorkbenchPage, startingPage: WorkbenchPage, results: "results" | "gseaResults",
): WorkbenchPage {
  return current === startingPage ? navigatePage(current, results) : current;
}
