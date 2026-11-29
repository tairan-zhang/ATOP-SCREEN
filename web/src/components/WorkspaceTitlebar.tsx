import { Button } from "../../vendor/beui/components/motion/button/base";
import { Breadcrumb, BreadcrumbItem, BreadcrumbList, BreadcrumbPage, BreadcrumbSeparator } from "../../vendor/beui/components/motion/breadcrumb";
import {Icon} from "./Icon";

type Props = {
  projectName: string; pageTitle: string; sidebarOpen: boolean; previewOpen: boolean;
  onToggleSidebar: () => void; onTogglePreview: () => void;
};
export function WorkspaceTitlebar(props: Props) {
  return <header className="product-titlebar">
    <div className="product-window-actions">
      <Button variant="secondary" size="icon" aria-label={props.sidebarOpen ? "Hide navigation" : "Show navigation"} aria-expanded={props.sidebarOpen}
        aria-controls="workspace-project-sidebar" onClick={props.onToggleSidebar}><Icon name="panel"/></Button>
    </div>
    <Breadcrumb className="screen-title"><BreadcrumbList>
      <BreadcrumbItem><span className="truncate">{props.projectName}</span></BreadcrumbItem>
      <BreadcrumbSeparator/>
      <BreadcrumbItem><h1><BreadcrumbPage>{props.pageTitle}</BreadcrumbPage></h1></BreadcrumbItem>
    </BreadcrumbList></Breadcrumb>
    <div className="product-window-actions">
      <Button variant="secondary" size="icon" aria-label={props.previewOpen ? "Hide preview" : "Show preview"} aria-expanded={props.previewOpen} onClick={props.onTogglePreview}><Icon name="panelRight"/></Button>
    </div>
  </header>;
}
