import { Loader } from "../../vendor/beui/components/motion/loader";

export function ProcessingIndicator({label}: {label:string}) {
  return <span className="inline-flex items-center gap-2" role="status"><span aria-hidden="true"><Loader size={14}/></span>{label}</span>;
}
