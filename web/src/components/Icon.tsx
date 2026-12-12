import {
  FolderOpen, Folders, ChartScatter, Network, ChartColumn, Search, Settings, ChevronsUpDown, TableProperties,
  CircleMinus, ArrowDown, ArrowLeft, ArrowRight, ArrowUp, ChartNoAxesCombined,
  Check, ChevronDown, ChevronLeft, ChevronRight, Dna, Download, FileText, Files, Folder,
  House, Image, Info, Moon, PanelLeft, PanelRight, Plus, RefreshCw,
  Sheet, SquarePen, Sun, Upload, X, type LucideIcon,
} from "lucide-react";

const icons: Record<string, LucideIcon> = {
  open: FolderOpen, library: Folders, scatter: ChartScatter, network: Network, bars: ChartColumn,
  search: Search, switch: ChevronsUpDown, table: TableProperties,
  activity: ChartNoAxesCombined, arrowDown: ArrowDown, arrowLeft: ArrowLeft,
  arrowRight: ArrowRight, arrowUp: ArrowUp, bar: ChartNoAxesCombined, check: Check,
  chevronDown: ChevronDown, chevronLeft: ChevronLeft, chevronRight: ChevronRight, close: X, database: Sheet,
  download: Download, file: Files, flask: Dna, folder: Folder, home: House, image: Image,
  info: Info, moon: Moon, newAnalysis: SquarePen, panel: PanelLeft, panelRight: PanelRight,
  pdf: FileText, play: ArrowRight, plus: Plus, refresh: RefreshCw, settings: Settings,
  sun: Sun, remove: CircleMinus, upload: Upload,
};

export function Icon({ name, size = 16 }: { name: string; size?: number }) {
  const Glyph = icons[name] ?? Info;
  return <Glyph aria-hidden="true" size={size} className="library-icon"/>;
}
