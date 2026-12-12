import { useId } from "react";

export type SelectFieldProps = {
  label: string;
  value: string;
  options: string[];
  optionLabels?: Record<string, string>;
  placeholder?: string;
  hint?: string;
  requirement?: "Required" | "Optional";
  disabled?: boolean;
  onChange: (value: string) => void;
};

export function SelectField({label, options, optionLabels, placeholder, hint, value, onChange, disabled}: SelectFieldProps) {
  const id = useId();
  const display = (option: string) => optionLabels && Object.hasOwn(optionLabels, option) ? optionLabels[option] : option;
  const known = options.includes(value);
  return <div className="field select-field">
    <label htmlFor={id}>{label}</label>
    <select id={id} value={value} onChange={event => onChange(event.currentTarget.value)}
      title={display(value)} disabled={disabled || !options.length}
      aria-describedby={hint ? id + "-hint" : undefined}>
      {!known && <option disabled value={value}>{display(value) || placeholder || "Choose…"}</option>}
      {options.map(option => <option key={option} value={option}>{display(option)}</option>)}
    </select>
    {hint && <small id={id + "-hint"}>{hint}</small>}
  </div>;
}
