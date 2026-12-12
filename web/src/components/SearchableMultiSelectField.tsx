import {useMemo, useState} from "react";
import { MultiSelect, MultiSelectContent, MultiSelectEmpty, MultiSelectInput, MultiSelectItem, MultiSelectList, MultiSelectTrigger, MultiSelectValue } from "../../vendor/beui/components/motion/multi-select/index";
type Props = {
  disabled?: boolean;
  emptyMessage?: string;
  hint?: string;
  label: string;
  onChange: (values: string[]) => void;
  options: string[];
  placeholder: string;
  searchPlaceholder?: string;
  values: string[];
};
export function SearchableMultiSelectField({label, options, values, onChange, placeholder, searchPlaceholder, emptyMessage, hint, disabled}: Props) {
  const [query, setQuery] = useState("");
  const matches = useMemo(() => options.filter(item => item.toLowerCase().includes(query.trim().toLowerCase())).slice(0,100), [query, options]);
  return <div className="field"><span>{label}</span>
    <MultiSelect value={values} onValueChange={onChange} disabled={disabled || !options.length} query={query} onQueryChange={setQuery}>
      <MultiSelectTrigger className="token-field"><MultiSelectValue placeholder="" chipClassName="field-token"/><MultiSelectInput aria-label={label} placeholder={values.length ? searchPlaceholder : placeholder}/></MultiSelectTrigger>
      <MultiSelectContent><MultiSelectList ariaLabel={label}>{matches.map(item => <MultiSelectItem key={item} value={item}>{item}</MultiSelectItem>)}</MultiSelectList>
        <MultiSelectEmpty>{emptyMessage ?? "No matches"}</MultiSelectEmpty>
      </MultiSelectContent>
    </MultiSelect>{hint && <small>{hint}</small>}</div>;
}
