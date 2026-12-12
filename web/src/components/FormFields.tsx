import { useId, useRef } from "react";
import { Input } from "../../vendor/beui/components/motion/input";
import { Checkbox } from "../../vendor/beui/components/motion/checkbox";

export function TextField({
  label,
  hint,
  value,
  onChange,
}: {
  label: string;
  hint?: string;
  value: string;
  onChange: (value: string) => void;
}) {
  return (
    <div className="field">
      <Input label={label} value={value} onChange={onChange} />
      {hint && <small>{hint}</small>}
    </div>
  );
}

export function CheckboxField({
  label,
  hint,
  checked,
  disabled = false,
  onChange,
}: {
  label: string;
  hint?: string;
  checked: boolean;
  disabled?: boolean;
  onChange: (value: boolean) => void;
}) {
  return (
    <div className="field">
      <Checkbox label={label} checked={checked} disabled={disabled} onCheckedChange={onChange} />
      {hint && <small>{hint}</small>}
    </div>
  );
}

type NumberFieldProps = {
  label: string;
  hint?: string;
  value: number;
  step?: string;
  min?: number;
  exclusiveMin?: boolean;
  max?: number;
  onChange: (value: number) => void;
};

export function NumberField({
  label,
  hint,
  value,
  step = "1",
  min = 0,
  exclusiveMin,
  max,
  onChange,
}: NumberFieldProps) {
  const id = useId();
  const initial = useRef(value);
  const integer = step === "1";
  const invalid =
    !Number.isFinite(value) ||
    (integer && !Number.isInteger(value)) ||
    (exclusiveMin ? value <= min : value < min) ||
    (max !== undefined && value > max);
  const kind = integer ? "a whole number" : "a number";
  const range = exclusiveMin
    ? `greater than ${min}`
    : max === undefined
      ? `of at least ${min}`
      : `from ${min} to ${max.toLocaleString()}`;
  return (
    <div className="field number-field">
      <label htmlFor={id}>{label}</label>
      <input
        id={id}
        type="number"
        required
        min={min}
        max={max}
        step={step}
        aria-invalid={invalid || undefined}
        aria-describedby={invalid || hint ? id + "-help" : undefined}
        value={Number.isFinite(value) ? String(value) : ""}
        onFocus={() => {
          initial.current = value;
        }}
        onKeyDown={(event) => {
          if (event.key !== "Escape" || event.nativeEvent.isComposing) return;
          event.preventDefault();
          onChange(initial.current);
        }}
        onChange={(event) => onChange(event.currentTarget.valueAsNumber)}
      />
      {(invalid || hint) && (
        <small id={id + "-help"} className={invalid ? "field-error" : undefined}>
          {invalid ? `Enter ${kind} ${range}.` : hint}
        </small>
      )}
    </div>
  );
}

export { SelectField } from "./SelectField";
export { MultiSelectField } from "./MultiSelectField";
export { ColorField } from "./ColorField";
