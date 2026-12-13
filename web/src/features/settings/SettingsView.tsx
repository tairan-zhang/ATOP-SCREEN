import { Button } from "../../../vendor/glisse/button";
import type { Theme } from "../../types/atop";

type Props = {
  onManage: (trigger: HTMLButtonElement) => void;
  setTheme: (theme: Theme) => void;
  theme: Theme;
};

const appearances = { system: "System", light: "Light", dark: "Dark" } as const;

export function SettingsView({ onManage, setTheme, theme }: Props) {
  return <div className="preferences">
    <div className="preference-row">
      <h2 id="appearance-label">Appearance</h2>
      <div className="theme-switcher" role="radiogroup" aria-labelledby="appearance-label">
        {(["system", "light", "dark"] as const).map(mode =>
          <label key={mode}>
            <input type="radio" name="appearance" value={mode} checked={theme === mode}
              onChange={() => setTheme(mode)} />
            <span aria-hidden="true" className="theme-preview" data-mode={mode}>
              <span/><span/>
            </span>
            {appearances[mode]}
          </label>)}
      </div>
    </div>
    <div className="preference-row">
      <h2>Projects</h2>
      <Button onClick={event => onManage(event.currentTarget)}>Manage Projects…</Button>
    </div>
  </div>;
}
