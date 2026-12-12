import { Button } from "../../vendor/beui/components/motion/button/base";
import { useEffect, useState } from "react";
import { desktopApi } from "../services/desktop-api";
import type { Artifact, FigureFormat } from "@atop-screen/ipc-contracts";
import figureFormats from "../../../packages/analysis-engine/inst/worker/figure-formats.json";
import { Icon } from "./Icon";
import { ProcessingIndicator } from "./ProcessingIndicator";
import { ErrorBanner } from "./WorkspacePrimitives";

type ArtifactPanelProps = {
  artifact: Artifact | null;
  projectName: string;
  projectPath: string;
};

function downloadTimestamp(date = new Date()) {
  const part = (value: number) => String(value).padStart(2, "0");
  return `${date.getFullYear()}_${part(date.getMonth() + 1)}_${part(date.getDate())}_${part(date.getHours())}_${part(date.getMinutes())}_${part(date.getSeconds())}`;
}

type Preview =
  | { kind: "loading" | "unavailable" }
  | { kind: "ready"; url: string }
  | { kind: "failed"; message: string };

const exportFormats = Object.keys(figureFormats) as FigureFormat[];
const previewFormats = exportFormats.filter(format => figureFormats[format].mimeType.startsWith("image/"));

export function ArtifactPanel(props: ArtifactPanelProps) {
  const { artifact, projectPath } = props;
  const key = JSON.stringify([projectPath, artifact?.id, ...exportFormats.map(format => artifact?.paths[format])]);
  return <FigurePanel key={key} {...props}/>;
}

function FigurePanel({ artifact, projectName, projectPath }: ArtifactPanelProps) {
  const [candidates] = useState(() => previewFormats.map(format => artifact?.paths[format])
    .filter((file): file is string => Boolean(file)));
  const [preview, setPreview] = useState<Preview>(() => ({ kind: candidates.length ? "loading" : "unavailable" }));
  const [attempt, setAttempt] = useState(0);
  const [exported, setExported] = useState<string[]>([]);
  const [downloading, setDownloading] = useState(false);
  const [downloadError, setDownloadError] = useState("");

  useEffect(() => {
    if (!candidates.length) return;
    setPreview({ kind: "loading" });
    let cancelled = false;
    let objectUrl = "";

    function releaseUrl() {
      if (objectUrl) URL.revokeObjectURL(objectUrl);
      objectUrl = "";
    }

    async function loadPreview() {
      let error = "";
      for (const file of candidates) {
        try {
          const { bytes, mimeType } = await desktopApi.readAssetBytes(file);
          if (cancelled) return;
          const previewBytes = new Uint8Array(bytes);
          objectUrl = URL.createObjectURL(new Blob([previewBytes.buffer], { type: mimeType }));
          const image = new Image();
          image.src = objectUrl;
          await image.decode();
          if (!cancelled) setPreview({ kind: "ready", url: objectUrl });
          return;
        } catch (reason) {
          releaseUrl();
          if (cancelled) return;
          error = reason instanceof Error ? reason.message : String(reason);
        }
      }
      if (!cancelled) setPreview({ kind: "failed", message: error || "Figure preview unavailable." });
    }
    void loadPreview();
    return () => {
      cancelled = true;
      releaseUrl();
    };
  }, [candidates, attempt]);

  async function downloadArtifactSet() {
    if (!artifact || downloading) return;
    setDownloading(true);
    setDownloadError("");
    setExported([]);
    try {
      const files = await desktopApi.downloadArtifacts(artifact.paths, `${projectName}_${artifact.downloadLabel || artifact.title}_${downloadTimestamp()}`, projectPath);
      setExported(files);
    } catch (reason) {
      setDownloadError(reason instanceof Error ? reason.message : String(reason));
    } finally {
      setDownloading(false);
    }
  }

  return <section className="figure-output" aria-label="Figure preview">
    <header className="canvas-heading artifact-action-bar">
      <Icon name="image"/><h2 title={artifact?.title}>{artifact?.title || "Figure Preview"}</h2>
      {exportFormats.some(format => artifact?.paths[format]) && <Button variant="secondary" aria-label={downloading ? "Exporting figure" : "Export Figure…"}
        title="Export Figure…" disabled={downloading} onClick={() => void downloadArtifactSet()} type="button">
        <Icon name="download" size={14}/>{downloading ? "Exporting…" : "Export Figure…"}
      </Button>}
    </header>
    {downloadError && <ErrorBanner message={downloadError}/>}
    {!!exported.length && <div className="export-confirmation" role="status">
      <Icon name="check"/>
      <span>Exported {exported.length === 1 ? "1 file" : exported.length + " files"} to </span>
      <span title={exported.join("\n")}>{exported[0].replace(/[^/\\]+$/, "")}</span>
    </div>}
    <div className="artifact-body">
      {!artifact ? <div className="artifact-empty"><Icon name="image" size={28}/><span>Create a figure to see its preview.</span></div> :
        preview.kind === "loading" ? <ProcessingIndicator label="Loading preview…"/> :
        preview.kind === "failed" ? <div className="preview-failure">
          <ErrorBanner message={preview.message}/>
          <Button variant="secondary" type="button" onClick={() => setAttempt(current => current + 1)}>Retry Preview</Button>
        </div> :
        preview.kind === "ready" ? <div className="image-preview"><img alt={artifact.title || "Figure preview"} src={preview.url}/></div> :
        <div className="artifact-empty">Preview unavailable.</div>}
    </div>
  </section>;
}
