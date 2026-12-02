import { Button } from "../../vendor/glisse/button";
import { Breadcrumb, BreadcrumbItem, BreadcrumbList, BreadcrumbPage, BreadcrumbSeparator } from "../../vendor/beui/components/motion/breadcrumb";
import {Icon} from "./Icon";

type Props = {
  projectName: string; pageTitle: string; sidebarOpen: boolean; previewOpen: boolean;
  onToggleSidebar: () => void; onTogglePreview: () => void;
};
export function WorkspaceTitlebar(props: Props) {
  return <header className="product-titlebar">
    <div className="product-window-actions">
      <Button size="md" icon={<Icon name="panel"/>} aria-label={props.sidebarOpen ? "Hide navigation" : "Show navigation"} aria-expanded={props.sidebarOpen}
        aria-controls="workspace-project-sidebar" onClick={props.onToggleSidebar}/>
    </div>
    <Breadcrumb className="screen-title"><BreadcrumbList>
      <BreadcrumbItem><span className="truncate">{props.projectName}</span></BreadcrumbItem>
      <BreadcrumbSeparator/>
      <BreadcrumbItem><h1><BreadcrumbPage>{props.pageTitle}</BreadcrumbPage></h1></BreadcrumbItem>
    </BreadcrumbList></Breadcrumb>
    <div className="product-window-actions">
      <Button size="md" icon={<Icon name="panelRight"/>} aria-label={props.previewOpen ? "Hide preview" : "Show preview"} aria-expanded={props.previewOpen} onClick={props.onTogglePreview}/>
    </div>
  </header>;
}
