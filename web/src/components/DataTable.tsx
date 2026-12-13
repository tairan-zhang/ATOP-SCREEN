import { type KeyboardEvent, useDeferredValue, useLayoutEffect, useMemo, useRef, useState } from "react";
import { useVirtualizer } from "@tanstack/react-virtual";
import { clamp, formatValue } from "../domain/format";
import { readStorage, storageKeys, writeStorage } from "../domain/storage";
import { Icon } from "./Icon";
import { useContentChange } from "../app/use-content-change";

type Row = Record<string, unknown>;
type Sort = { key: string; direction: "ascending" | "descending" };
const noRows: Row[] = [];
const rowHeight = 30;
const collator = new Intl.Collator(undefined, { numeric: true, sensitivity: "base" });

// Keep only column indices and a schema fingerprint in local preferences.
function schemaId(label: string, keys: string[]) {
  let hash = 2166136261;
  for (const char of JSON.stringify([label, ...keys]))
    hash = Math.imul(hash ^ char.codePointAt(0)!, 16777619);
  return String(hash >>> 0);
}
type WidthHistory = [string, [number, number][]][];
function savedWidths(id: string) {
  const history = readStorage<WidthHistory>(storageKeys.columnWidths, []);
  if (!Array.isArray(history)) return new Map<number, number>();
  const entries = history.find(item => Array.isArray(item) && item[0] === id)?.[1];
  return new Map<number, number>(Array.isArray(entries) ? entries.filter(entry =>
    Array.isArray(entry) && Number.isSafeInteger(entry[0]) && Number.isFinite(entry[1])) : []);
}

const pageSizes = [10, 25, 50, 100, 0];

function matchesCell(value: unknown, term: string) {
  if (value == null) return false;
  if (String(value).toLocaleLowerCase().includes(term)) return true;
  // Also accept what people see and copy, including grouping and rounding.
  return (
    (typeof value === "object" ||
      (typeof value === "number" && !Number.isInteger(value)) ||
      (typeof value === "number" && Math.abs(value) >= 1000 && /[^0-9]/.test(term))) &&
    formatValue(value).toLocaleLowerCase().includes(term)
  );
}

function selectCell(cell: HTMLTableCellElement) {
  cell.scrollIntoView({ block: "nearest", inline: "nearest" });
  window.getSelection()?.selectAllChildren(cell);
}

// One table tab stop, even for virtualized tables. Enter starts cell navigation.
// Leaving selection as native text keeps Edit > Copy and drag selection working.
function navigateCells(event: KeyboardEvent<HTMLDivElement>) {
  if (
    event.target !== event.currentTarget ||
    event.altKey ||
    event.ctrlKey ||
    event.metaKey ||
    event.shiftKey
  )
    return;
  const pane = event.currentTarget;
  const selection = window.getSelection();
  const anchor = selection?.anchorNode;
  const cell = (anchor instanceof Element ? anchor : anchor?.parentElement)?.closest("td");
  if (event.key === "Enter") {
    const top = pane.getBoundingClientRect().top + rowHeight;
    const rows = pane.querySelectorAll<HTMLTableRowElement>("tbody tr[aria-rowindex]");
    const first = Array.from(rows).find((row) => row.getBoundingClientRect().top >= top - 1);
    if (first) {
      event.preventDefault();
      selectCell(first.cells[0]);
    }
    return;
  }
  if (
    !cell ||
    !pane.contains(cell) ||
    !selection ||
    selection.isCollapsed ||
    selection.toString() !== cell.textContent
  )
    return;
  const row = cell.closest("tr")!;
  let next: Element | null = null;
  switch (event.key) {
    case "ArrowDown":
      next = row.nextElementSibling?.children[cell.cellIndex] ?? null;
      break;
    case "ArrowUp":
      next = row.previousElementSibling?.children[cell.cellIndex] ?? null;
      break;
    case "ArrowRight":
      next = cell.nextElementSibling;
      break;
    case "ArrowLeft":
      next = cell.previousElementSibling;
      break;
    case "Home":
      next = row.firstElementChild;
      break;
    case "End":
      next = row.lastElementChild;
      break;
    case "Escape":
      selection.removeAllRanges();
      break;
    default:
      return;
  }
  event.preventDefault();
  if (next instanceof HTMLTableCellElement && !next.closest("[aria-hidden=true]")) selectCell(next);
}

function savedPageSize() {
  const size = readStorage(storageKeys.rowsPerPage, 50);
  return pageSizes.includes(size) ? size : 50;
}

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
      const minimum = numeric ? 42 : 64;
      const width = numeric
        ? clamp(Math.max(key.length * 8 + 30, Math.ceil(length * 7.5) + 16), minimum, 360)
        : clamp(length * 8 + 24, 88, 360);
      return { key, numeric, minimum, width };
    });
  }, [source]);
  const schema = useMemo(() => schemaId(label, columns.map(column => column.key)), [label, columns]);
  const [widths, setWidths] = useState(() => savedWidths(schema));
  const [available, setAvailable] = useState(0);
  const footer = useRef<HTMLElement>(null);
  useLayoutEffect(() => setWidths(savedWidths(schema)), [schema]);
  const [sort, setSort] = useState<Sort | null>(null);
  const search = useRef<HTMLInputElement>(null);
  const [finding, setFinding] = useState(false);
  const [query, setQuery] = useState("");
  const term = useDeferredValue(query.trim().toLocaleLowerCase());
  const filtered = useMemo(
    () =>
      !term ? source : source.filter((row) => Object.values(row).some((value) => matchesCell(value, term))),
    [source, term],
  );
  useLayoutEffect(() => {
    const open = () => {
      if (finding) search.current?.select();
      else setFinding(true);
    };
    document.addEventListener("atop-find", open);
    return () => document.removeEventListener("atop-find", open);
  }, [finding]);
  useLayoutEffect(() => {
    if (finding) search.current?.select();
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
  const [pageSize, setPageSize] = useState(savedPageSize);
  const [requestedPage, setPage] = useState(1);
  const total = ordered.length;
  const limit = pageSize || Math.max(total, 1);
  const pages = Math.max(1, Math.ceil(total / limit));
  const page = Math.min(requestedPage, pages);
  const rangeRef = useContentChange<HTMLSpanElement>(`${pageSize}/${page}`);
  const offset = (page - 1) * limit;
  const count = Math.min(limit, total - offset);
  const virtual = count > 250;
  const jumpToPage = (field: HTMLInputElement) => {
    const text = field.value.trim();
    const next = /^\d+$/.test(text) ? clamp(Number(text), 1, pages) : page;
    field.value = String(next);
    setPage(next);
  };
  const changeSize = (size: number) => {
    setPageSize(size);
    setPage(size ? Math.floor(offset / size) + 1 : 1);
    writeStorage(storageKeys.rowsPerPage, size);
  };
  useLayoutEffect(() => setPage(1), [ordered]);
  const viewport = useVirtualizer({
    count,
    enabled: virtual,
    getScrollElement: () => scroll.current,
    estimateSize: () => rowHeight,
    overscan: 12,
    paddingStart: rowHeight,
  });
  useLayoutEffect(() => {
    if (scroll.current) scroll.current.scrollTop = 0;
  }, [ordered, page, pageSize]);
  useLayoutEffect(() => {
    setQuery("");
    setFinding(false);
    setSort(null);
    if (scroll.current) scroll.current.scrollLeft = 0;
  }, [source]);

  // Measure the scrollport (excluding native scrollbars) and reserve the
  // actual footer height even when pagination wraps onto a second line.
  useLayoutEffect(() => {
    const pane = scroll.current, bar = footer.current;
    if (!pane || !bar) return;
    const surface = pane.closest<HTMLElement>(".product-surface");
    const measure = () => {
      // clientWidth rounds fractional CSS pixels up at some DPI/zoom pairs.
      // Leave one pixel for rounding to avoid a zero-travel horizontal bar.
      setAvailable(Math.max(0, pane.clientWidth - 1));
      surface?.style.setProperty("--pagination-height", Math.ceil(bar.getBoundingClientRect().height) + "px");
    };
    const observer = new ResizeObserver(measure);
    observer.observe(pane);
    observer.observe(bar);
    measure();
    return () => {
      observer.disconnect();
      surface?.style.removeProperty("--pagination-height");
    };
  }, [columns.length]);

  // Fit the final few rows when the whole table fits at a readable density.
  useLayoutEffect(() => {
    const pane = scroll.current;
    if (!pane || virtual) return;
    const fit = () => {
      const available = pane.clientHeight - rowHeight;
      pane.toggleAttribute("data-compact", count >= 6 && available < 6 * rowHeight);
      pane.toggleAttribute("data-fit", available >= count * 24 && available < count * rowHeight);
    };
    fit();
    const observer = new ResizeObserver(fit);
    observer.observe(pane);
    return () => {
      observer.disconnect();
      pane.removeAttribute("data-fit");
      pane.removeAttribute("data-compact");
    };
  }, [count, virtual, columns.length]);

  if (!columns.length)
    return (
      <div className="empty-table">
        <Icon name="database" size={18} />
        <span>{empty}</span>
      </div>
    );
  const range = viewport.getVirtualItems();
  const start = virtual ? (range[0]?.index ?? 0) : 0;
  const end = virtual ? (range.at(-1)?.index ?? -1) + 1 : count;
  const spacer = (count: number) =>
    count > 0 ? (
      <tr aria-hidden="true">
        <td colSpan={columns.length} style={{ height: count * rowHeight, padding: 0 }} />
      </tr>
    ) : null;
  // Distribute spare space only among automatic columns. Limit compression
  // so wide schemas scroll inside the table instead of hiding every value.
  let remaining = available, natural = 0, floor = 0;
  const sizes = columns.map(({ width, minimum }, i) => {
    const fixed = widths.get(i);
    if (fixed !== undefined) {
      const size = clamp(fixed, minimum, 1600);
      remaining -= size;
      return size;
    }
    const size = Math.max(minimum, Math.ceil(width * .78));
    natural += width;
    floor += size;
    return size;
  });
  const ratio = Math.max(0, remaining - floor) / Math.max(1, natural - floor);
  let remainder = 0;
  columns.forEach(({ width }, i) => {
    if (widths.has(i)) return;
    const exact = remainder + (remaining >= natural ? width * remaining / natural :
      sizes[i] + (width - sizes[i]) * ratio);
    sizes[i] = Math.floor(exact + 1e-6);
    remainder = exact - sizes[i];
  });
  const resize = (index: number, width?: number, save = true) => {
    const next = new Map(widths);
    if (width === undefined) next.delete(index);
    else next.set(index, clamp(Math.round(width), columns[index].minimum, 1600));
    setWidths(next);
    if (!save) return;
    const history = readStorage<WidthHistory>(storageKeys.columnWidths, []);
    const others = Array.isArray(history) ? history.filter(item => Array.isArray(item) && item[0] !== schema) : [];
    if (next.size) others.unshift([schema, [...next]]);
    writeStorage(storageKeys.columnWidths, others.slice(0, 32));
  };
  return (
    <>
      <div
        className="row-filter"
        hidden={!finding}
        inert={!finding}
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
      <div
        className="data-table-wrap"
        ref={scroll}
        tabIndex={0}
        role="region"
        aria-label={label}
        aria-description="Press Return to select a cell. Use the arrow keys to move and Escape to clear."
        onKeyDown={navigateCells}
        onContextMenu={(event) => {
          const cell = (event.target as Element).closest<HTMLTableCellElement>("tr[aria-rowindex] td");
          if (!cell) return;
          const selection = window.getSelection();
          if (selection && !selection.isCollapsed && selection.containsNode(cell, true)) return;
          event.currentTarget.focus({ preventScroll: true });
          selectCell(cell);
        }}
        onDoubleClick={(event) => {
          const cell = (event.target as Element).closest<HTMLTableCellElement>("tr[aria-rowindex] td");
          if (cell) selectCell(cell);
        }}
      >
        <table
          aria-label={label}
          aria-rowcount={count + 1}
          style={{ width: sizes.reduce((a, b) => a + b, 0) }}
        >
          <colgroup>
            {columns.map(({ key }, i) => (
              <col key={key} style={{ width: sizes[i] }} />
            ))}
          </colgroup>
          <thead>
            <tr aria-rowindex={1}>
              {columns.map(({ key, numeric }, i) => {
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
                      {direction && <span aria-hidden="true" className="sort-indicator">↑</span>}
                    </button>
                    <span
                      role="separator"
                      tabIndex={0}
                      aria-label={"Resize " + key}
                      aria-orientation="vertical"
                      aria-valuenow={sizes[i]}
                      aria-valuemin={columns[i].minimum}
                      aria-valuemax={1600}
                      title="Drag to resize. Double-click or press Return to reset."
                      onDoubleClick={() => resize(i)}
                      onKeyDown={(event) => {
                        if (event.key === "Enter") {
                          event.preventDefault();
                          resize(i);
                          return;
                        }
                        if (event.key !== "ArrowLeft" && event.key !== "ArrowRight") return;
                        event.preventDefault();
                        resize(i, sizes[i] + (event.key === "ArrowRight" ? 8 : -8));
                      }}
                      onPointerDown={(event) => {
                        if (event.button !== 0) return;
                        const handle = event.currentTarget;
                        handle.setPointerCapture(event.pointerId);
                        const origin = event.clientX;
                        let last: number | undefined;
                        handle.onpointermove = (move) => {
                          last = sizes[i] + move.clientX - origin;
                          resize(i, last, false);
                        };
                        handle.onlostpointercapture = () => {
                          handle.onpointermove = null;
                          if (last !== undefined) resize(i, last);
                          handle.onlostpointercapture = null;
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
            {ordered.slice(offset + start, offset + end).map((row, index) => (
              <tr key={offset + start + index} aria-rowindex={start + index + 2}>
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
            {spacer(count - end)}
          </tbody>
        </table>
        {!ordered.length && <p className="empty-table">No matching rows</p>}
      </div>
      <nav ref={footer} className="table-pagination" aria-label={label + " pagination"}>
        <label>
          <span>
            Rows<span className="page-detail"> per page</span>
          </span>
          <select
            aria-label="Rows per page"
            value={pageSize}
            onChange={(event) => changeSize(Number(event.target.value))}
          >
            {pageSizes.map((size) => (
              <option key={size} value={size}>
                {size || "All"}
              </option>
            ))}
          </select>
        </label>
        <span ref={rangeRef} className="page-range" role="status" aria-atomic="true">
          {total
            ? `${(offset + 1).toLocaleString()}–${(offset + count).toLocaleString()} of ${total.toLocaleString()}`
            : "0 rows"}
        </span>
        <div className="page-navigation">
          <button
            type="button"
            aria-label="Previous page"
            title="Previous page"
            disabled={page === 1}
            onClick={() => setPage(page - 1)}
          >
            <Icon name="chevronLeft" />
          </button>
          <span className="page-detail">Page</span>
          <input
            key={page}
            type="text"
            inputMode="numeric"
            aria-label="Page number"
            defaultValue={page}
            disabled={pages === 1}
            style={{ width: String(pages).length + 3 + "ch" }}
            onFocus={(event) => event.currentTarget.select()}
            onKeyDown={(event) => {
              if (event.key !== "Enter" && event.key !== "Escape") return;
              event.preventDefault();
              if (event.key === "Enter") jumpToPage(event.currentTarget);
              else event.currentTarget.value = String(page);
              scroll.current?.focus();
            }}
            onBlur={(event) => jumpToPage(event.currentTarget)}
          />
          <span>/ {pages.toLocaleString()}</span>
          <button
            type="button"
            aria-label="Next page"
            title="Next page"
            disabled={page === pages}
            onClick={() => setPage(page + 1)}
          >
            <Icon name="chevronRight" />
          </button>
        </div>
      </nav>
    </>
  );
}
