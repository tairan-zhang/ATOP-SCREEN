import type { ReactNode } from "react";
import { Collapsible, CollapsibleContent, CollapsibleIndicator, CollapsibleTrigger } from "../../vendor/beui/components/motion/collapsible";

export function ParameterDisclosure({ label, defaultOpen, children }: {
  label: string;
  defaultOpen?: boolean;
  children: ReactNode;
}) {
  return <Collapsible className="parameter-disclosure" defaultOpen={defaultOpen}>
    <CollapsibleTrigger>{label}<CollapsibleIndicator/></CollapsibleTrigger>
    <CollapsibleContent className="data-[state=open]:overflow-visible" contentClassName="pt-2">{children}</CollapsibleContent>
  </Collapsible>;
}
