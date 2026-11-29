import { Loader } from "../../vendor/beui/components/motion/loader";

export function ProcessingIndicator({label}: {label:string}) {
  return <span className="inline-flex items-center gap-2"><Loader size={14} label={label}/>{label}</span>;
}
