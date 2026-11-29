const fs = require("node:fs");
const path = require("node:path");
const { realpathWithMissing, resolveWithin, sameFileIdentity, fileVersion, sameFileVersion } = require("./paths.cjs");

const legacyAssetMimeTypes = {
  ".jpg": "image/jpeg",
  ".jpeg": "image/jpeg",
  ".webp": "image/webp",
  ".gif": "image/gif",
};

function downloadFileName(value) {
  return String(value || "ATOP_SCREEN_figure")
    .trim()
    .replace(/[\\/:*?"<>|]+/g, "-")
    .replace(/\s+/g, "_")
    .replace(/_+/g, "_")
    .replace(/^_+|_+$/g, "")
    .slice(0, 160) || "ATOP_SCREEN_figure";
}

function exportLocation(root, file) {
  const resolved = resolveWithin(root, file, { allowMissing: true });
  if (!resolved) throw new Error("The export location is unavailable inside the selected folder.");
  return resolved;
}

function ownsExportStage(file) {
  return sameFileIdentity(file.directoryIdentity, fileVersion(file.directory));
}

function copyToExportStage(file, source, copy) {
  if (!ownsExportStage(file)) throw new Error("The figure export staging directory changed.");
  const input = fs.openSync(source, "r");
  try {
    const mode = fs.fstatSync(input).mode & 0o7777;
    const output = fs.openSync(copy.path, "wx", mode);
    try {
      const buffer = Buffer.allocUnsafe(128 * 1024);
      let bytesRead;
      while ((bytesRead = fs.readSync(input, buffer)) > 0) {
        let offset = 0;
        while (offset < bytesRead) {
          const written = fs.writeSync(output, buffer, offset, bytesRead - offset);
          if (written === 0) throw new Error("The staged figure write did not complete.");
          offset += written;
        }
      }
      fs.fchmodSync(output, mode);
    } finally {
      // Capture the inode even when writing failed so rollback can remove this copy.
      try { copy.version = fs.fstatSync(output, { bigint: true }); }
      finally { fs.closeSync(output); }
    }
  } finally {
    fs.closeSync(input);
  }
  if (!ownsExportStage(file)) throw new Error("The figure export staging directory changed.");
}

function publishFigureSet(files) {
  if (new Set(files.map(({ resolvedDestination }) => resolvedDestination)).size !== files.length) {
    throw new Error("Figure formats must resolve to separate export files.");
  }
  const sources = new Set(files.map(({ asset }) => asset.resolvedPath));
  if (files.some(({ asset, resolvedDestination }) =>
    resolvedDestination !== asset.resolvedPath && sources.has(resolvedDestination))) {
    throw new Error("A figure export destination would overwrite a source figure.");
  }
  const staged = [];
  try {
    for (const { asset, resolvedDestination } of files) {
      if (asset.resolvedPath === resolvedDestination) continue;
      const existing = fileVersion(resolvedDestination);
      if (existing && !existing.isFile()) throw new Error("A figure export destination is not a file.");
      // Adjacent staging keeps the replacement on the destination filesystem.
      const directory = fs.mkdtempSync(path.join(path.dirname(resolvedDestination), ".atop-export-"));
      const replacement = { path: path.join(directory, "replacement") };
      const backup = existing ? { path: path.join(directory, "previous") } : null;
      const directoryIdentity = fileVersion(directory);
      const file = { directory, directoryIdentity, replacement, backup, resolvedDestination, existing, published: false };
      staged.push(file);
      copyToExportStage(file, asset.resolvedPath, replacement);
      if (backup) copyToExportStage(file, resolvedDestination, backup);
    }

    for (const file of staged) {
      const current = fileVersion(file.resolvedDestination);
      if (!sameFileVersion(file.existing, current)) {
        throw new Error(`A figure export destination changed while preparing the export: ${file.resolvedDestination}`);
      }
      if (!ownsExportStage(file)) throw new Error("The figure export staging directory changed.");
      if (!sameFileVersion(file.replacement.version, fileVersion(file.replacement.path))
          || (file.backup && !sameFileVersion(file.backup.version, fileVersion(file.backup.path)))) {
        throw new Error("A staged figure file changed before publication.");
      }
      fs.renameSync(file.replacement.path, file.resolvedDestination);
      file.published = true;
    }
  } catch (error) {
    const unrecovered = [];
    for (const file of staged.reverse()) {
      if (!file.published) continue;
      let verifiedBackup;
      try {
        if (file.backup) {
          if (!ownsExportStage(file) || !sameFileVersion(file.backup.version, fileVersion(file.backup.path))) {
            throw new Error("the staged backup changed or became unavailable");
          }
          verifiedBackup = file.backup.path;
        }
        const current = fileVersion(file.resolvedDestination);
        if (!file.backup && !current) continue;
        // Rename can change ctime. Compare identity, permissions and modification time for rollback.
        if (!sameFileVersion(file.replacement.version, current, { renamed: true })) {
          throw new Error("the destination changed after publication");
        }
        if (verifiedBackup) fs.renameSync(verifiedBackup, file.resolvedDestination);
        else fs.rmSync(file.resolvedDestination, { force: true });
      } catch (rollbackError) {
        file.retainBackup = Boolean(file.backup);
        const location = `${file.resolvedDestination}: ${rollbackError.message}`;
        unrecovered.push(verifiedBackup
          ? `${location} (previous copy at ${verifiedBackup})`
          : location);
      }
    }
    if (unrecovered.length) {
      throw new Error(`Figure export failed and could not restore ${unrecovered.join(", ")}.`, { cause: error });
    }
    throw error;
  } finally {
    for (const file of staged) {
      if (file.retainBackup) continue;
      try {
        if (!ownsExportStage(file)) continue;
        for (const copy of [file.replacement, file.backup]) {
          if (copy?.version && sameFileVersion(copy.version, fileVersion(copy.path))) {
            fs.unlinkSync(copy.path);
          }
        }
        fs.rmdirSync(file.directory);
      } catch { /* Leave externally changed files and nonempty directories in place. */ }
    }
  }
}

function createFigureFiles(fileAccess, figureFormats) {
  const exportFormats = Object.keys(figureFormats);

  function resolveAsset(assetPath, roots, { allowMissing = false } = {}) {
    if (typeof assetPath !== "string" || assetPath.trim().length === 0) {
      throw new TypeError("Asset path must be a non-empty string");
    }
    const requestedPath = path.resolve(assetPath);
    let resolvedPath;
    for (const root of roots) {
      resolvedPath = resolveWithin(root, requestedPath, { allowMissing: true });
      if (resolvedPath) break;
    }
    if (!resolvedPath) throw new Error("Preview access was not granted for this file");
    const extension = path.extname(resolvedPath).toLowerCase();
    const format = extension.slice(1);
    const settings = Object.hasOwn(figureFormats, format) ? figureFormats[format] : undefined;
    const mimeType = settings?.mimeType ?? legacyAssetMimeTypes[extension];
    if (!mimeType) throw new TypeError("Only image, SVG, and PDF previews are supported");
    const info = fs.statSync(resolvedPath, { throwIfNoEntry: false });
    if (!info) {
      if (allowMissing) return null;
      throw new Error("The figure file is no longer available");
    }
    if (!info.isFile()) throw new TypeError("Preview target is not a file");
    const maxBytes = (settings?.maxMiB ?? 25) * 1024 * 1024;
    if (info.size > maxBytes) throw new RangeError("Preview file is too large");
    return { extension, mimeType, resolvedPath };
  }

  function exportAssets(assets, roots, formats) {
    return formats.flatMap(format => {
      const reference = assets?.[format];
      if (!reference) return [];
      const asset = resolveAsset(reference, roots, { allowMissing: true });
      if (!asset) return [];
      if (asset.extension !== `.${format}`) throw new TypeError("The figure format does not match its file");
      return [{ format, asset }];
    });
  }

  function readAsset(assetPath) {
    const { mimeType, resolvedPath } = resolveAsset(assetPath, fileAccess.assetRoots());
    return { mimeType, bytes: fs.readFileSync(resolvedPath) };
  }

  function readDataUrl(assetPath) {
    const { mimeType, bytes } = readAsset(assetPath);
    return `data:${mimeType};base64,${bytes.toString("base64")}`;
  }

  function readBytes(assetPath) {
    const { mimeType, bytes } = readAsset(assetPath);
    return { mimeType, bytes: new Uint8Array(bytes) };
  }

  function prepareDownload(assetPath) {
    const asset = resolveAsset(assetPath, fileAccess.assetRoots());
    return {
      name: path.basename(asset.resolvedPath),
      extension: asset.extension.slice(1),
      saveTo(filePath) {
        const destination = path.resolve(filePath);
        const source = resolveAsset(assetPath, fileAccess.assetRoots());
        if (source.extension !== asset.extension) throw new Error("The figure format changed while saving");
        publishFigureSet([{ asset: source, resolvedDestination: realpathWithMissing(destination) }]);
        return destination;
      },
    };
  }

  function prepareExport(assets, baseName, requestedProjectDirectory) {
    const workspaceRoots = fileAccess.workspaceRoots();
    const available = exportAssets(assets, fileAccess.assetRoots(workspaceRoots), exportFormats);
    if (!available.length) throw new Error("No downloadable figure assets are available");
    const formats = available.map(({ format }) => format);
    const projectRoot = typeof requestedProjectDirectory === "string"
      ? workspaceRoots.find((root) => path.resolve(root) === path.resolve(requestedProjectDirectory))
      : null;
    const projectDirectory = projectRoot ? path.join(projectRoot, "exports") : null;

    return {
      projectDirectory,
      formats,
      saveTo(directory) {
        const registeredRoots = fileAccess.workspaceRoots();
        if (directory === projectDirectory && !registeredRoots.includes(projectRoot)) {
          throw new Error("The project export folder is no longer available");
        }
        const current = exportAssets(assets, fileAccess.assetRoots(registeredRoots), formats);
        if (!current.length) throw new Error("No downloadable figure assets are available");
        const prefix = downloadFileName(baseName);
        const destinationRoot = directory === projectDirectory ? projectRoot : directory;
        const resolvedDirectory = exportLocation(destinationRoot, directory);
        const files = current.map(({ format, asset }) => {
          const destination = path.join(directory, `${prefix}_${format.toUpperCase()}.${format}`);
          return { asset, destination, resolvedDestination: exportLocation(destinationRoot, destination) };
        });
        fs.mkdirSync(resolvedDirectory, { recursive: true });
        publishFigureSet(files);
        return files.map(({ destination }) => destination);
      },
    };
  }

  return { readDataUrl, readBytes, prepareDownload, prepareExport };
}

module.exports = { createFigureFiles };
