import { Button } from "../../vendor/beui/components/motion/button/base";
import {
  AnimatedSidebar, AnimatedSidebarContent, AnimatedSidebarFooter, AnimatedSidebarGroup,
  AnimatedSidebarGroupLabel, AnimatedSidebarHeader, AnimatedSidebarMenu,
  AnimatedSidebarMenuButton, AnimatedSidebarMenuItem,
} from "../../vendor/beui/components/motion/animated-sidebar";
import type { GseaResult, ProcessResult, Project, View } from "@atop-screen/ipc-contracts";
import type { PlotSection } from "../domain/analysis-settings";
import { Icon } from "./Icon";

type ModuleLink = { id: string; label: string; icon: string; view: View; plotSection?: PlotSection; requiresAnalysis?: boolean; requiresGsea?: boolean };

const modules: { id: string; label: string; icon: string; children: ModuleLink[] }[] = [
  { id: "screen", label: "Screen analysis", icon: "flask", children: [
    { id: "screen-setup", label: "Analysis setup", icon: "activity", view: "analysis" },
    { id: "screen-results", label: "Results", icon: "database", view: "results", requiresAnalysis: true },
  ] },
  { id: "pathway", label: "Pathway enrichment", icon: "bar", children: [
    { id: "pathway-setup", label: "Analysis setup", icon: "activity", view: "gsea", requiresAnalysis: true },
    { id: "pathway-results", label: "Results", icon: "database", view: "gseaResults", requiresGsea: true },
  ] },
  { id: "visualization", label: "Visualization", icon: "image", children: [
    { id: "visual-sgrna", label: "sgRNA", icon: "activity", view: "visualize", plotSection: "sgrna", requiresAnalysis: true },
    { id: "visual-gene", label: "Gene", icon: "image", view: "visualize", plotSection: "gene", requiresAnalysis: true },
    { id: "visual-pathway", label: "Pathway", icon: "bar", view: "visualize", plotSection: "pathway", requiresAnalysis: true },
  ] },
];

type Props = {
  project: Project; view: View; plotSection: PlotSection; analysis: ProcessResult | null; gsea: GseaResult | null;
  onCreateProject: (trigger: HTMLButtonElement) => void;
  onNewAnalysis: () => void;
  onOpenLibrary: (trigger: HTMLButtonElement) => void;
  onNavigate: (view: View, section?: PlotSection) => void;
  onOpenAnalysis: (id: string) => void; onOpenGsea: (id: string, runId: string) => void;
  open: boolean;
};

export function Sidebar(props: Props) {
  return <AnimatedSidebar id="workspace-project-sidebar" variant="sidebar" collapsible="offcanvas"
    ariaLabel="Project navigation" panelClassName="workspace-sidebar" inert={!props.open}>
    <AnimatedSidebarHeader>
      <div className="sidebar-brand"><img src={import.meta.env.BASE_URL + "brand/atop-glass.png"} alt=""/> ATOP SCREEN</div>
      <AnimatedSidebarMenu>
        <AnimatedSidebarMenuItem><AnimatedSidebarMenuButton icon={<Icon name="home"/>} isActive={props.view === "home"} onSelect={() => props.onNavigate("home")}>Home</AnimatedSidebarMenuButton></AnimatedSidebarMenuItem>
        <AnimatedSidebarMenuItem><AnimatedSidebarMenuButton icon={<Icon name="newAnalysis"/>} onSelect={props.onNewAnalysis}>New analysis</AnimatedSidebarMenuButton></AnimatedSidebarMenuItem>
      </AnimatedSidebarMenu>
      <div className="sidebar-toolbar"><Button variant="ghost" size="icon" aria-label="Choose project folder" title="Choose project folder" onClick={event => props.onCreateProject(event.currentTarget)}><Icon name="plus"/></Button>
        <Button variant="ghost" size="icon" aria-label="Manage projects" title="Manage projects" onClick={event => props.onOpenLibrary(event.currentTarget)}><Icon name="folder"/></Button></div>
    </AnimatedSidebarHeader>
    <AnimatedSidebarContent className="workspace-session-list">
      {modules.map(group => <AnimatedSidebarGroup key={group.id}>
        <AnimatedSidebarGroupLabel>{group.label}</AnimatedSidebarGroupLabel>
        <AnimatedSidebarMenu>
          {group.children.map(item => <AnimatedSidebarMenuItem key={item.id}>
            <AnimatedSidebarMenuButton icon={<Icon name={item.icon}/>}
              disabled={Boolean(item.requiresAnalysis && !props.analysis || item.requiresGsea && !props.gsea)}
              isActive={props.view === item.view && (!item.plotSection || props.plotSection === item.plotSection)}
              onSelect={() => props.onNavigate(item.view, item.plotSection)}>
              {item.label}
            </AnimatedSidebarMenuButton>
          </AnimatedSidebarMenuItem>)}
        </AnimatedSidebarMenu>
      </AnimatedSidebarGroup>)}
      {Boolean(props.project.analyses?.length) && <AnimatedSidebarGroup>
        <AnimatedSidebarGroupLabel>{props.project.name}</AnimatedSidebarGroupLabel>
        <AnimatedSidebarMenu>
          {props.project.analyses?.map(item => <AnimatedSidebarMenuItem key={item.id}>
            <AnimatedSidebarMenuButton icon={<Icon name="flask"/>} onSelect={() => props.onOpenAnalysis(item.id)}>{item.name}</AnimatedSidebarMenuButton>
            {item.gseaRuns.map(run => <AnimatedSidebarMenuButton key={run.id} className="nested" icon={<Icon name="bar"/>}
              onSelect={() => props.onOpenGsea(item.id, run.id)}>{run.name}</AnimatedSidebarMenuButton>)}
          </AnimatedSidebarMenuItem>)}
        </AnimatedSidebarMenu>
      </AnimatedSidebarGroup>}
    </AnimatedSidebarContent>
    <AnimatedSidebarFooter>
      <AnimatedSidebarMenu><AnimatedSidebarMenuItem>
        <AnimatedSidebarMenuButton icon={<Icon name="settings"/>} isActive={props.view === "settings"}
          onSelect={() => props.onNavigate("settings")}>Runtime settings</AnimatedSidebarMenuButton>
      </AnimatedSidebarMenuItem></AnimatedSidebarMenu>
    </AnimatedSidebarFooter>
  </AnimatedSidebar>;
}
