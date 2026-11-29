function isRecord(value) {
  return value !== null && typeof value === "object" && !Array.isArray(value);
}

function rows(value) {
  if (value == null) return [];
  return Array.isArray(value) && value.every(isRecord) ? value : null;
}

function text(value, fallback) {
  return typeof value === "string" ? value : fallback;
}

function count(value, fallback) {
  return Number.isSafeInteger(value) && value >= 0 ? value : fallback;
}

function screenResult(value) {
  if (!isRecord(value) || !isRecord(value.tables)) return null;
  const stored = value.tables;
  if (stored.genes === undefined && stored.sgrna === undefined) return null;
  const tables = { ...stored, genes: rows(stored.genes), sgrna: rows(stored.sgrna) };
  if (!tables.genes || !tables.sgrna) return null;
  for (const key of ["filtered", "ncsExcluded", "ncsQc", "mageckGenes", "mageckGuides"]) {
    if (stored[key] != null && !rows(stored[key])) return null;
  }
  tables.filtered ??= null;
  const summary = isRecord(value.summary) ? value.summary : {};
  return {
    ...value,
    status: text(value.status, "completed"),
    summary: {
      ...summary,
      processedSgrnaRows: count(summary.processedSgrnaRows, tables.sgrna.length),
      geneRows: count(summary.geneRows, tables.genes.length),
      filteredRows: count(summary.filteredRows, tables.filtered?.length ?? 0),
      parameters: isRecord(summary.parameters) ? summary.parameters : {},
    },
    tables,
  };
}

function pathwayResult(value) {
  if (!isRecord(value) || (value.positive === undefined && value.negative === undefined)) return null;
  const positive = rows(value.positive);
  const negative = rows(value.negative);
  if (!positive || !negative) return null;
  const { pathwayHighlights, ...result } = value;
  const decoded = { ...result, status: text(value.status, "completed"), positive, negative };
  if (isRecord(pathwayHighlights) && ["positive", "negative"].every(direction =>
    Array.isArray(pathwayHighlights[direction]) && pathwayHighlights[direction].every(option =>
      isRecord(option) && typeof option.pathwayId === "string" && Array.isArray(option.genes) &&
      option.genes.every(gene => typeof gene === "string")))) {
    decoded.pathwayHighlights = pathwayHighlights;
  }
  return decoded;
}

function inputInspection(value, sourceName) {
  if (!isRecord(value) || !Array.isArray(value.columns) || !value.columns.every(column => typeof column === "string")) return null;
  const preview = rows(value.preview);
  if (!preview) return null;
  return {
    ...value,
    fileName: text(value.fileName, sourceName),
    preview,
    previewRows: count(value.previewRows, preview.length),
    fileSize: count(value.fileSize, 0),
  };
}

function figureResult(value, plot) {
  if (!isRecord(value)) return null;
  if (typeof value.title !== "string" && typeof value.plotType !== "string") return null;
  const indexedType = text(plot.type, "");
  const storedType = text(value.plotType, "");
  if (indexedType && storedType && indexedType !== storedType) return null;
  return {
    ...value,
    status: text(value.status, "completed"),
    title: text(value.title, text(plot.title, "Figure")),
    plotType: indexedType || storedType,
    parameters: isRecord(value.parameters) ? value.parameters : undefined,
  };
}

function figurePreview(value, plot) {
  if (!isRecord(value) || (!isRecord(value.paths) && typeof value.title !== "string")) return null;
  return {
    ...value,
    id: text(value.id, text(plot.id, plot.visualizationFile)),
    title: text(value.title, text(plot.title, "Figure")),
    downloadLabel: text(value.downloadLabel, undefined),
  };
}

module.exports = { isRecord, screenResult, pathwayResult, inputInspection, figureResult, figurePreview };
