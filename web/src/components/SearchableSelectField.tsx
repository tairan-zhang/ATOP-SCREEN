import {useMemo, useState} from "react";
import { Combobox, ComboboxContent, ComboboxEmpty, ComboboxInput, ComboboxItem, ComboboxList, ComboboxTrigger } from "../../vendor/beui/components/motion/combobox";
type SearchableSelectFieldProps = {
  label: string;
  onChange: (value: string) => void;
  options: string[];
  placeholder: string;
  disabled?: boolean;
  emptyMessage?: string;
  hint?: string;
  searchPlaceholder?: string;
  summaryNoun?: string;
  value: string;
};
export function SearchableSelectField({label, options, value, onChange, placeholder, searchPlaceholder, emptyMessage, hint, disabled}: SearchableSelectFieldProps) {
  const [query, setQuery] = useState("");
  const matches = useMemo(() => options.filter(item => item.toLowerCase().includes(query.trim().toLowerCase())).slice(0,100), [query, options]);
  return <div className="field"><span>{label}</span>
    <Combobox value={value} onValueChange={onChange} disabled={disabled || !options.length}
      query={query} onQueryChange={setQuery}>
      <ComboboxTrigger className="search-field"><ComboboxInput aria-label={label} placeholder={searchPlaceholder ?? (value || placeholder)}/></ComboboxTrigger>
      <ComboboxContent><ComboboxList ariaLabel={label}>{matches.map(item => <ComboboxItem key={item} value={item}>{item}</ComboboxItem>)}</ComboboxList>
        <ComboboxEmpty>{emptyMessage ?? "No matches"}</ComboboxEmpty>
      </ComboboxContent>
    </Combobox>{hint && <small>{hint}</small>}</div>;
}
