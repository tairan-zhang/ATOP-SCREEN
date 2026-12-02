import { Button } from "../../vendor/glisse/button";
import {
  Sidebar as GlisseSidebar, SidebarContent, SidebarFooter, SidebarGroup, SidebarGroupContent,
  SidebarGroupLabel, SidebarHeader, SidebarMenu, SidebarMenuButton, SidebarMenuItem,
  SidebarMenuSub, SidebarMenuSubButton, SidebarMenuSubItem,
} from "../../vendor/glisse/sidebar";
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
  return <GlisseSidebar id="workspace-project-sidebar" collapsible="offcanvas"
    aria-label="Project navigation" className="workspace-sidebar" inert={!props.open}>
    <div className="sidebar-window-drag" aria-hidden="true"/>
    <SidebarHeader>
      <div className="sidebar-brand">
        <img src={import.meta.env.BASE_URL + "brand/atop-glass.png"} alt=""/>
        <span>ATOP SCREEN</span>
        <div className="sidebar-toolbar">
          <Button size="sm" icon={<Icon name="plus"/>} aria-label="Choose project folder" title="Choose project folder"
            onClick={event => props.onCreateProject(event.currentTarget)}/>
          <Button size="sm" icon={<Icon name="folder"/>} aria-label="Manage projects" title="Manage projects"
            onClick={event => props.onOpenLibrary(event.currentTarget)}/>
        </div>
      </div>
      <SidebarMenu>
        <SidebarMenuItem><SidebarMenuButton isActive={props.view === "home"} onClick={() => props.onNavigate("home")}><Icon name="home"/><span>Home</span></SidebarMenuButton></SidebarMenuItem>
        <SidebarMenuItem><SidebarMenuButton onClick={props.onNewAnalysis}><Icon name="newAnalysis"/><span>New analysis</span></SidebarMenuButton></SidebarMenuItem>
      </SidebarMenu>
    </SidebarHeader>
    <SidebarContent>
      {modules.map(group => <SidebarGroup key={group.id}>
        <SidebarGroupLabel>{group.label}</SidebarGroupLabel>
        <SidebarGroupContent><SidebarMenu>
          {group.children.map(item => <SidebarMenuItem key={item.id}>
            <SidebarMenuButton
              disabled={Boolean(item.requiresAnalysis && !props.analysis || item.requiresGsea && !props.gsea)}
              isActive={props.view === item.view && (!item.plotSection || props.plotSection === item.plotSection)}
              onClick={() => props.onNavigate(item.view, item.plotSection)}>
              <Icon name={item.icon}/><span>{item.label}</span>
            </SidebarMenuButton>
          </SidebarMenuItem>)}
        </SidebarMenu></SidebarGroupContent>
      </SidebarGroup>)}
      {Boolean(props.project.analyses?.length) && <SidebarGroup>
        <SidebarGroupLabel>{props.project.name}</SidebarGroupLabel>
        <SidebarGroupContent><SidebarMenu>
          {props.project.analyses?.map(item => <SidebarMenuItem key={item.id}>
            <SidebarMenuButton onClick={() => props.onOpenAnalysis(item.id)}><Icon name="flask"/><span>{item.name}</span></SidebarMenuButton>
            {item.gseaRuns.length > 0 && <SidebarMenuSub>
              {item.gseaRuns.map(run => <SidebarMenuSubItem key={run.id}>
                <SidebarMenuSubButton onClick={() => props.onOpenGsea(item.id, run.id)}>
                  <Icon name="bar"/><span>{run.name}</span>
                </SidebarMenuSubButton>
              </SidebarMenuSubItem>)}
            </SidebarMenuSub>}
          </SidebarMenuItem>)}
        </SidebarMenu></SidebarGroupContent>
      </SidebarGroup>}
    </SidebarContent>
    <SidebarFooter>
      <SidebarMenu><SidebarMenuItem>
        <SidebarMenuButton isActive={props.view === "settings"} onClick={() => props.onNavigate("settings")}>
          <Icon name="settings"/><span>Runtime settings</span>
        </SidebarMenuButton>
      </SidebarMenuItem></SidebarMenu>
    </SidebarFooter>
  </GlisseSidebar>;
}
