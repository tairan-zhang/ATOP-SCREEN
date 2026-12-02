import { Button } from "../../vendor/glisse/button";
import { Icon } from "./Icon";
import { Tip } from "./Tooltip";

type QuickActionProps = {
  icon: string;
  label: string;
  onClick: () => void;
  disabled?: boolean;
  disabledReason?: string;
};

export function QuickAction({ icon, label, onClick, disabled = false, disabledReason = "" }: QuickActionProps) {
  return (
    <Tip label={disabledReason} disabled={!disabled || !disabledReason}>
      <span className="quick-action-tip">
        <Button size="lg" className="quick-action" icon={<Icon name={icon}/>} disabled={disabled} onClick={onClick}>
          <span>{label}</span>
          <Icon name="chevronRight" size={15} />
        </Button>
      </span>
    </Tip>
  );
}
