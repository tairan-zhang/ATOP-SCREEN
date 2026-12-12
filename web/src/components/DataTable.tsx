import { useDeferredValue, useLayoutEffect, useMemo, useRef, useState } from "react";
import { useVirtualizer } from "@tanstack/react-virtual";
import { clamp, formatValue } from "../domain/format";
import { Icon } from "./Icon";

type Row = Record<string, unknown>;
type Sort = { key: string; direction: "ascending" | "descending" };
const noRows: Row[] = [];
const rowHeight = 30;
const collator = new Intl.Collator(undefined, { numeric: true, sensitivity: "base" });

export function FindRowsButton() {
  return (
    <button
      type="button"
      className="find-rows"
      title="Filter Rows…"
      aria-label="Filter rows"
      onClick={() => document.dispatchEvent(new Event("atop-find"))}
    >
      <Icon name="search" />
    </button>
  );
}

export function DataTable({
  rows,
  label,
  empty = "No result rows yet.",
}: {
  label: string;
  rows: readonly Row[] | null | undefined;
  empty?: string;
}) {
  const source = rows ?? noRows;
  const columns = useMemo(() => {
    const keys = new Set<string>();
    for (const row of source) for (const key of Object.keys(row)) keys.add(key);
    const sample = source.slice(0, 80);
    return Array.from(keys, (key) => {
      const numeric = typeof sample.find((row) => row[key] != null)?.[key] === "number";
      const length = Math.max(key.length + 2, ...sample.map((row) => formatValue(row[key]).length));
      return { key, numeric, width: clamp(length * 8 + 24, 88, 360) };
    });
  }, [source]);
  const [widths, setWidths] = useState(new Map<string, number>());
  const [sort, setSort] = useState<Sort | null>(null);
  const search = useRef<HTMLInputElement>(null);
  const [finding, setFinding] = useState(false);
  const [query, setQuery] = useState("");
  const term = useDeferredValue(query.trim().toLocaleLowerCase());
  const filtered = useMemo(
    () =>
      !term
        ? source
        : source.filter((row) =>
            Object.values(row).some(
              (value) => value != null && String(value).toLocaleLowerCase().includes(term),
            ),
          ),
    [source, term],
  );
  useLayoutEffect(() => {
    const open = () => {
      setFinding(true);
      search.current?.select();
    };
    document.addEventListener("atop-find", open);
    return () => document.removeEventListener("atop-find", open);
  }, []);
  useLayoutEffect(() => {
    if (finding) search.current?.focus();
  }, [finding]);
  const close = () => {
    setFinding(false);
    setQuery("");
    scroll.current?.focus();
  };
  const ordered = useMemo(() => {
    if (!sort) return filtered;
    const { key, direction } = sort;
    return [...filtered].sort((a, b) => {
      const x = a[key],
        y = b[key];
      if (x == null || y == null) return Number(x == null) - Number(y == null);
      const difference =
        typeof x === "number" && typeof y === "number" ? x - y : collator.compare(String(x), String(y));
      return direction === "ascending" ? difference : -difference;
    });
  }, [filtered, sort]);
  const scroll = useRef<HTMLDivElement>(null);
  const virtual = ordered.length > 250;
  const viewport = useVirtualizer({
    count: ordered.length,
    enabled: virtual,
    getScrollElement: () => scroll.current,
    estimateSize: () => rowHeight,
    overscan: 12,
    paddingStart: rowHeight,
  });
  useLayoutEffect(() => {
    if (scroll.current) scroll.current.scrollTop = 0;
  }, [ordered]);
  useLayoutEffect(() => {
    setQuery("");
    setFinding(false);
    setSort(null);
    setWidths(new Map());
    if (scroll.current) scroll.current.scrollLeft = 0;
  }, [source]);

  // Fit the final few rows when the whole table fits at a readable density.
  useLayoutEffect(() => {
    const pane = scroll.current;
    if (!pane || virtual) return;
    const fit = () => {
      const available = pane.clientHeight - rowHeight;
      pane.toggleAttribute(
        "data-fit",
        available >= ordered.length * 24 && available < ordered.length * rowHeight,
      );
    };
    fit();
    const observer = new ResizeObserver(fit);
    observer.observe(pane);
    return () => {
      observer.disconnect();
      pane.removeAttribute("data-fit");
    };
  }, [ordered.length, virtual, columns.length]);

  if (!columns.length)
    return (
      <div className="empty-table">
        <Icon name="database" size={18} />
        <span>{empty}</span>
      </div>
    );
  const range = viewport.getVirtualItems();
  const start = virtual ? (range[0]?.index ?? 0) : 0;
  const end = virtual ? (range.at(-1)?.index ?? -1) + 1 : ordered.length;
  const spacer = (count: number) =>
    count > 0 ? (
      <tr aria-hidden="true">
        <td colSpan={columns.length} style={{ height: count * rowHeight, padding: 0 }} />
      </tr>
    ) : null;
  const sizes = columns.map(({ key, width }) => widths.get(key) ?? width);
  const resize = (key: string, width: number) =>
    setWidths((current) => new Map(current).set(key, clamp(width, 64, 1600)));
  return (
    <>
      {finding && (
        <div
          className="row-filter"
          role="search"
          onKeyDown={(event) => {
            if (event.key === "Escape") {
              event.preventDefault();
              close();
            }
          }}
        >
          <input
            type="search"
            aria-label="Filter rows"
            placeholder="Filter rows"
            ref={search}
            value={query}
            onChange={(event) => setQuery(event.target.value)}
          />
          <span role="status">
            {ordered.length.toLocaleString()} of {source.length.toLocaleString()}
          </span>
          <button type="button" onClick={close}>
            Done
          </button>
        </div>
      )}
      <div className="data-table-wrap" ref={scroll} tabIndex={0} role="region" aria-label={label}>
        <table
          aria-label={label}
          aria-rowcount={ordered.length + 1}
          style={{ width: sizes.reduce((a, b) => a + b, 0) }}
        >
          <colgroup>
            {columns.map(({ key }, i) => (
              <col key={key} style={{ width: sizes[i] }} />
            ))}
          </colgroup>
          <thead>
            <tr aria-rowindex={1}>
              {columns.map(({ key, numeric, width }, i) => {
                const direction = sort?.key === key ? sort.direction : undefined;
                return (
                  <th key={key} scope="col" aria-sort={direction} className={numeric ? "numeric" : undefined}>
                    <button
                      type="button"
                      title={key}
                      onClick={() =>
                        setSort(
                          direction === "descending"
                            ? null
                            : { key, direction: direction ? "descending" : "ascending" },
                        )
                      }
                    >
                      {key}
                      {direction && <span aria-hidden="true">{direction === "ascending" ? " ↑" : " ↓"}</span>}
                    </button>
                    <span
                      role="separator"
                      tabIndex={0}
                      aria-label={"Resize " + key}
                      aria-orientation="vertical"
                      aria-valuenow={sizes[i]}
                      aria-valuemin={64}
                      aria-valuemax={1600}
                      onDoubleClick={() => resize(key, width)}
                      onKeyDown={(event) => {
                        if (event.key !== "ArrowLeft" && event.key !== "ArrowRight") return;
                        event.preventDefault();
                        resize(key, sizes[i] + (event.key === "ArrowRight" ? 8 : -8));
                      }}
                      onPointerDown={(event) => {
                        if (event.button !== 0) return;
                        const handle = event.currentTarget;
                        handle.setPointerCapture(event.pointerId);
                        const origin = event.clientX;
                        handle.onpointermove = (move) => resize(key, sizes[i] + move.clientX - origin);
                        handle.onlostpointercapture = () => {
                          handle.onpointermove = null;
                        };
                      }}
                    />
                  </th>
                );
              })}
            </tr>
          </thead>
          <tbody>
            {spacer(start)}
            {ordered.slice(start, end).map((row, index) => (
              <tr key={start + index} aria-rowindex={start + index + 2}>
                {columns.map(({ key }) => {
                  const value = row[key];
                  const numeric = typeof value === "number";
                  const text = formatValue(value);
                  return (
                    <td
                      key={key}
                      className={numeric ? "numeric" : undefined}
                      title={numeric ? String(value) : text}
                    >
                      {text}
                    </td>
                  );
                })}
              </tr>
            ))}
            {spacer(ordered.length - end)}
          </tbody>
        </table>
        {!ordered.length && <p className="empty-table">No matching rows</p>}
      </div>
    </>
  );
}
