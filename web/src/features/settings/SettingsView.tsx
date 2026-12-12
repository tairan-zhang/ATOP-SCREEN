import { Button } from "../../../vendor/beui/components/motion/button/base";
import type { Theme } from "../../types/atop";
import { ProcessingIndicator } from "../../components/ProcessingIndicator";
import { ErrorBanner } from "../../components/WorkspacePrimitives";
import type { RuntimeHealth } from "./runtime-health";
import { Icon } from "../../components/Icon";
import { desktopApi } from "../../services/desktop-api";

type Props = {
  health: RuntimeHealth;
  onRefresh: () => void;
  setTheme: (theme: Theme) => void;
  theme: Theme;
};

export function SettingsView({ health, onRefresh, setTheme, theme }: Props) {
  const result = health.phase === "checked" ? health.result : null;
  const checking = health.phase === "checking";
  const runtimeTitle =
    health.phase === "failed" || (result && result.status !== "ready")
      ? "R disconnected"
      : result
        ? "R connected"
        : "R runtime";
  const functions =
    result &&
    Object.entries(result.functions)
      .filter(([, available]) => available)
      .map(([name]) => name);
  return (
    <div className="preferences">
      <section className="appearance-card">
        <fieldset>
          <legend>Appearance</legend>
          <div className="theme-switcher">
            {(["system", "light", "dark"] as const).map((mode) => (
              <label key={mode}>
                <input
                  type="radio"
                  name="appearance"
                  value={mode}
                  checked={theme === mode}
                  onChange={() => setTheme(mode)}
                />
                {mode === "system" ? "System" : mode === "light" ? "Light" : "Dark"}
              </label>
            ))}
          </div>
        </fieldset>
      </section>
      <section className="settings-card" aria-busy={checking}>
        <header className="result-summary-top">
          <h2 role="status">{runtimeTitle}</h2>
          <Button variant="secondary" disabled={checking} onClick={onRefresh} type="button">
            {checking ? (
              <ProcessingIndicator label="Checking R…" />
            ) : (
              <>
                <Icon name="refresh" />
                Check Connection
              </>
            )}
          </Button>
        </header>
        {health.phase === "failed" ? (
          <ErrorBanner message={health.message} />
        ) : (
          <details className="runtime-details">
            <summary>Runtime Details</summary>
            <dl className="settings-grid">
              <SettingRow
                label="Platform"
                value={
                  desktopApi.isDesktop()
                    ? `Electron · ${desktopApi.platform() === "darwin" ? "macOS" : desktopApi.platform()}`
                    : "Browser preview"
                }
              />
              <SettingRow
                label="R version"
                value={result?.rVersion?.replace(/^R version /, "") ?? "Not checked"}
              />
              <SettingRow label="Loaded modules" value={result?.loadedModules?.join(", ") || "Not loaded"} />
              <SettingRow
                label="Analysis functions"
                value={functions ? functions.join(", ") || "Unavailable" : "Not checked"}
              />
            </dl>
          </details>
        )}
      </section>
    </div>
  );
}

function SettingRow({ label, value }: { label: string; value: string }) {
  return (
    <div className="setting-row">
      <dt>{label}</dt>
      <dd>{value}</dd>
    </div>
  );
}
