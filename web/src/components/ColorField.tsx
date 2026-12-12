import {
  ColorPicker, ColorPickerArea, ColorPickerContent, ColorPickerHexInput,
  ColorPickerHue, ColorPickerTrigger,
} from "../../vendor/beui/components/motion/color-picker";

type ColorFieldProps = {
  hint?: string;
  label: string;
  onChange: (value: string) => void;
  value: string;
};

export function ColorField({ hint, label, onChange, value }: ColorFieldProps) {
  return (
    <div className="field color-field" role="group" aria-label={label}>
      <span className="field-label">{label}</span>
      <ColorPicker alpha={false} value={value} onValueChange={next => onChange(next.toUpperCase())} aria-label={label}>
        <ColorPickerTrigger aria-label={`${label} ${value.toUpperCase()}`}>
          {value.toUpperCase()}
        </ColorPickerTrigger>
        <ColorPickerContent className="color-popover" align="end" aria-label={`${label} color`}>
          <ColorPickerArea label={`${label} saturation and brightness`}/>
          <ColorPickerHue label={`${label} hue`}/>
          <ColorPickerHexInput aria-label={`${label} hexadecimal value`}/>
        </ColorPickerContent>
      </ColorPicker>
      {hint && <small>{hint}</small>}
    </div>
  );
}
