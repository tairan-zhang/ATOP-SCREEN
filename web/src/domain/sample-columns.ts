export function readSavedSampleColumns(value: unknown, available: readonly string[]) {
  if (Array.isArray(value)) {
    return value.filter((column): column is string => typeof column === "string" && column.length > 0);
  }
  if (typeof value !== "string") return undefined;
  // R serializes vectors of length one as strings. A real header can include commas or spaces.
  if (available.includes(value)) return [value];
  return value.split(",").map((column) => column.trim()).filter(Boolean);
}
