import {MultiSelect, MultiSelectContent, MultiSelectInput, MultiSelectTrigger, MultiSelectValue, MultiSelectItem, MultiSelectList, MultiSelectEmpty} from "../../vendor/beui/components/motion/multi-select/index";

type MultiSelectFieldProps = {
  label: string;
  values: string[];
  options: string[];
  placeholder?: string;
  hint?: string;
  requirement?: "Required" | "Optional";
  disabled?: boolean;
  onChange: (values: string[]) => void;
};

export function MultiSelectField({label, values, options, placeholder, hint, disabled, onChange}: MultiSelectFieldProps) {
  return <div className="field" role="group" aria-label={label}><span>{label}</span>
    <MultiSelect value={values} onValueChange={onChange} disabled={disabled || !options.length}>
      <MultiSelectTrigger className="token-field"><MultiSelectValue placeholder="" chipClassName="field-token"/><MultiSelectInput aria-label={label} placeholder={values.length ? undefined : placeholder ?? "Choose columns…"}/></MultiSelectTrigger>
      <MultiSelectContent><MultiSelectList ariaLabel={label}>{options.map(value => <MultiSelectItem key={value} value={value}>{value}</MultiSelectItem>)}</MultiSelectList><MultiSelectEmpty>No matches</MultiSelectEmpty></MultiSelectContent>
    </MultiSelect>{hint && <small>{hint}</small>}
  </div>;
}
