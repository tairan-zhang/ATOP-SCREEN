import { Card } from "../../../vendor/beui/components/motion/card";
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
  const runtimeTitle = health.phase === "failed" || (result && result.status !== "ready")
    ? "R disconnected"
    : result ? "R connected" : "R runtime";
  const functions = result && Object.entries(result.functions)
    .filter(([, available]) => available)
    .map(([name]) => name);
  return <div className="workspace-view">
    <Card size="compact" className="settings-card" aria-busy={checking}>
      <header className="result-summary-top">
        <h2>{runtimeTitle}</h2>
        <Button variant="secondary" disabled={checking} onClick={onRefresh} type="button">
          {checking ? <ProcessingIndicator label="Checking R…"/> : <><Icon name="refresh"/>Refresh</>}
        </Button>
      </header>
      {health.phase === "failed" ? <ErrorBanner message={health.message}/> : <div className="settings-grid">
        <SettingRow label="Desktop shell" value={desktopApi.isDesktop() ? `Electron · ${desktopApi.platform()}` : "Browser preview"}/>
        <SettingRow label="R version" value={result?.rVersion ?? "Not checked"}/>
        <SettingRow label="Loaded modules" value={result?.loadedModules?.join(", ") || "Not loaded"}/>
        <SettingRow label="Analysis functions" value={functions ? functions.join(", ") || "Unavailable" : "Not checked"}/>
      </div>}
    </Card>
    <Card size="compact" className="appearance-card">
      <h2>Theme</h2>
      <div className="theme-switcher">
        <Button variant={theme === "dark" ? "primary" : "secondary"} aria-pressed={theme === "dark"} onClick={() => setTheme("dark")} type="button"><Icon name="moon"/>Dark</Button>
        <Button variant={theme === "light" ? "primary" : "secondary"} aria-pressed={theme === "light"} onClick={() => setTheme("light")} type="button"><Icon name="sun"/>Light</Button>
      </div>
    </Card>
  </div>;
}

function SettingRow({ label, value }: { label: string; value: string }) {
  return <div className="setting-row"><span>{label}</span><strong title={value}>{value}</strong></div>;
}
