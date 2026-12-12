import { Button } from "../../vendor/glisse/button";
import {Icon} from "./Icon";

type Props = {
  projectName: string; pageTitle: string; sidebarOpen: boolean; previewOpen: boolean;
  canStart: boolean; onChoose: (trigger: HTMLButtonElement) => void; onNew: () => void;
  inspectorOpen: boolean; onToggleInspector?: () => void;
  onToggleSidebar: () => void; onTogglePreview?: () => void;
};
export function WorkspaceTitlebar(props: Props) {
  return <header className="product-titlebar">
    <div className="product-window-actions">
      <Button size="md" icon={<Icon name="panel"/>} title={props.sidebarOpen ? "Hide Sidebar" : "Show Sidebar"} aria-label={props.sidebarOpen ? "Hide Sidebar" : "Show Sidebar"} aria-expanded={props.sidebarOpen}
        aria-controls="workspace-project-sidebar" onClick={props.onToggleSidebar}/>
    </div>
    <div className="screen-title">
      <h1 title={props.pageTitle}>{props.pageTitle}</h1>
      <span title={props.projectName}>{props.projectName}</span>
    </div>
    <div className="toolbar-group" role="group" aria-label="Project actions">
      <button type="button" title="Choose Project Folder…" aria-label="Choose Project Folder…"
        onClick={event => props.onChoose(event.currentTarget)}><Icon name="open" size={18}/></button>
      <button type="button" title="New Analysis" aria-label="New Analysis" disabled={!props.canStart} onClick={props.onNew}>
        <Icon name="newAnalysis" size={17}/><span>New Analysis</span>
      </button>
    </div>
    {props.onTogglePreview && <div className="product-window-actions">
      <Button size="md" icon={<Icon name="image"/>} aria-controls="workspace-content"
        title={props.previewOpen ? "Hide Figure Preview" : "Show Figure Preview"}
        aria-label={props.previewOpen ? "Hide Figure Preview" : "Show Figure Preview"}
        aria-expanded={props.previewOpen} onClick={props.onTogglePreview}/>
    </div>}
    {props.onToggleInspector && <div className="product-window-actions">
      <Button size="md" icon={<Icon name="panelRight"/>} aria-controls="parameter-pane"
        title={props.inspectorOpen ? "Hide Inspector" : "Show Inspector"}
        aria-label={props.inspectorOpen ? "Hide Inspector" : "Show Inspector"}
        aria-expanded={props.inspectorOpen} onClick={props.onToggleInspector}/>
    </div>}
  </header>;
}
