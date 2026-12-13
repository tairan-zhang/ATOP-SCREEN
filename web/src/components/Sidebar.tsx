import {
  Sidebar as GlisseSidebar, SidebarContent, SidebarFooter, SidebarGroup, SidebarGroupContent,
  SidebarGroupLabel, SidebarHeader, SidebarMenu, SidebarMenuButton, SidebarMenuItem,
  SidebarMenuSub, SidebarMenuSubButton, SidebarMenuSubItem,
} from "../../vendor/glisse/sidebar";
import type { GseaResult, ProcessResult, Project, View } from "@atop-screen/ipc-contracts";
import type { PlotSection } from "../domain/analysis-settings";
import { useEffect, useState } from "react";
import type { ProjectAnalysis } from "@atop-screen/ipc-contracts";
import { runTitle, runDetail } from "../domain/run-labels";
import { Icon } from "./Icon";

type ModuleLink = { id: string; label: string; icon: string; view: View; plotSection?: PlotSection; requiresAnalysis?: boolean; requiresGsea?: boolean };

const modules: { id: string; label: string; icon: string; children: ModuleLink[] }[] = [
  { id: "screen", label: "Screen analysis", icon: "flask", children: [
    { id: "screen-setup", label: "Analyze Counts", icon: "flask", view: "analysis" },
    { id: "screen-results", label: "Screen Results", icon: "table", view: "results", requiresAnalysis: true },
  ] },
  { id: "pathway", label: "Pathway enrichment", icon: "bar", children: [
    { id: "pathway-setup", label: "Enrich Pathways", icon: "network", view: "gsea", requiresAnalysis: true },
    { id: "pathway-results", label: "Pathway Results", icon: "bars", view: "gseaResults", requiresGsea: true },
  ] },
  { id: "visualization", label: "Visualization", icon: "image", children: [
    { id: "visual-sgrna", label: "sgRNA", icon: "activity", view: "visualize", plotSection: "sgrna", requiresAnalysis: true },
    { id: "visual-gene", label: "Gene", icon: "scatter", view: "visualize", plotSection: "gene", requiresAnalysis: true },
    { id: "visual-pathway", label: "Pathway", icon: "bars", view: "visualize", plotSection: "pathway", requiresAnalysis: true, requiresGsea: true },
  ] },
];

type Props = {
  project: Project; view: View; plotSection: PlotSection; analysis: ProcessResult | null; gsea: GseaResult | null;
  onOpenLibrary: (trigger: HTMLButtonElement) => void;
  onNavigate: (view: View, section?: PlotSection) => void;
  onOpenAnalysis: (id: string) => void; onOpenGsea: (id: string, runId: string) => void;
  open: boolean;
  activeAnalysisId: string | null;
  activeGseaId: string | null;
};

function ArchiveBranch({ item, activeAnalysisId, activeGseaId, onOpenAnalysis, onOpenGsea }:
  Pick<Props, "activeAnalysisId" | "activeGseaId" | "onOpenAnalysis" | "onOpenGsea"> & { item: ProjectAnalysis }) {
  const active = activeAnalysisId === item.id;
  const [open, setOpen] = useState(active);
  useEffect(() => { if (active) setOpen(true); }, [active, activeGseaId]);
  return <SidebarMenuItem collapsible={item.gseaRuns.length > 0} open={open} onOpenChange={setOpen}>
    <SidebarMenuButton title={[runTitle(item), runDetail(item)].join("\n")} data-current-run={active || undefined}
      aria-label={`${runTitle(item)}${active ? ", current analysis" : ""}`}
      onClick={event => { event.preventDefault(); setOpen(true); onOpenAnalysis(item.id); }}>
      <Icon name={active ? "check" : "flask"}/><span>{runTitle(item)}</span>
    </SidebarMenuButton>
    {item.gseaRuns.length > 0 && <SidebarMenuSub>
      {item.gseaRuns.map(run => {
        const current = active && activeGseaId === run.id;
        return <SidebarMenuSubItem key={run.id}>
          <SidebarMenuSubButton title={[runTitle(run), runDetail(run)].join("\n")} data-current-run={current || undefined}
            aria-label={`${runTitle(run)} for ${runTitle(item)}${current ? ", current run" : ""}`}
            onClick={() => onOpenGsea(item.id, run.id)}>
            <Icon name={current ? "check" : "bar"}/><span>{runTitle(run)}</span>
          </SidebarMenuSubButton>
        </SidebarMenuSubItem>;
      })}
    </SidebarMenuSub>}
  </SidebarMenuItem>;
}

export function Sidebar(props: Props) {
  return <GlisseSidebar id="workspace-project-sidebar" collapsible="offcanvas"
    onKeyDown={event => {
      if (!["ArrowDown", "ArrowUp", "Home", "End"].includes(event.key)) return;
      const rows = Array.from(event.currentTarget.querySelectorAll<HTMLElement>("[data-lg-sidebar-row]:enabled:not([data-lg-collapsed] *)"));
      const index = rows.indexOf(event.target as HTMLElement);
      if (index < 0) return;
      event.preventDefault();
      const next = event.key === "Home" ? 0 : event.key === "End" ? rows.length - 1 :
        index + (event.key === "ArrowDown" ? 1 : -1);
      rows[next]?.focus();
    }}
    aria-label="Project navigation" className="workspace-sidebar" inert={!props.open}>
    <div className="sidebar-window-drag" aria-hidden="true"/>
    <SidebarHeader>
      <button type="button" className="project-switcher" title={`Manage Projects… — ${props.project.name}`}
        aria-label={`Manage Projects, ${props.project.name}`} onClick={event => props.onOpenLibrary(event.currentTarget)}>
        <Icon name="folder" size={24}/>
        <span><strong>{props.project.name}</strong><small>Projects</small></span>
        <Icon name="switch" size={14}/>
      </button>
      <SidebarMenu>
        <SidebarMenuItem><SidebarMenuButton isActive={props.view === "home"} onClick={() => props.onNavigate("home")}><Icon name="home"/><span>Home</span></SidebarMenuButton></SidebarMenuItem>
      </SidebarMenu>
    </SidebarHeader>
    <SidebarContent>
      {modules.map(group => <SidebarGroup key={group.id}>
        <SidebarGroupLabel>{group.label}</SidebarGroupLabel>
        <SidebarGroupContent><SidebarMenu>
          {group.children.map(item => <SidebarMenuItem key={item.id}>
            <SidebarMenuButton
              aria-label={item.view === "visualize" ? item.label + " plots" : item.label}
              title={item.requiresAnalysis && !props.analysis ? "Complete a screen analysis first" :
                item.requiresGsea && !props.gsea ? "Complete pathway enrichment first" : undefined}
              disabled={Boolean(item.requiresAnalysis && !props.analysis || item.requiresGsea && !props.gsea)}
              isActive={props.view === item.view && (!item.plotSection || props.plotSection === item.plotSection)}
              onClick={() => props.onNavigate(item.view, item.plotSection)}>
              <Icon name={item.icon}/><span>{item.label}</span>
            </SidebarMenuButton>
          </SidebarMenuItem>)}
        </SidebarMenu></SidebarGroupContent>
      </SidebarGroup>)}
      {Boolean(props.project.analyses?.length) && <SidebarGroup>
        <SidebarGroupLabel>Saved analyses</SidebarGroupLabel>
        <SidebarGroupContent><SidebarMenu>
          {props.project.analyses?.map(item => <ArchiveBranch key={item.id} item={item}
            activeAnalysisId={props.activeAnalysisId} activeGseaId={props.activeGseaId}
            onOpenAnalysis={props.onOpenAnalysis} onOpenGsea={props.onOpenGsea}/>)}
        </SidebarMenu></SidebarGroupContent>
      </SidebarGroup>}
    </SidebarContent>
    <SidebarFooter>
      <SidebarMenu><SidebarMenuItem>
        <SidebarMenuButton isActive={props.view === "settings"} onClick={() => props.onNavigate("settings")}>
          <Icon name="settings"/><span>Settings</span>
        </SidebarMenuButton>
      </SidebarMenuItem></SidebarMenu>
    </SidebarFooter>
  </GlisseSidebar>;
}
