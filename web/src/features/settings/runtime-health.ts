import type { HealthResult } from "@atop-screen/ipc-contracts";
import { createRevisionGuard } from "../../domain/revision-guard";

export type RuntimeHealth =
  | { phase: "idle" | "checking" }
  | { phase: "checked"; result: HealthResult }
  | { phase: "failed"; message: string };

export function createRuntimeHealthCheck(
  check: () => Promise<HealthResult>, publish: (health: RuntimeHealth) => void,
) {
  const requests = createRevisionGuard();
  return async () => {
    const isCurrent = requests.begin();
    publish({ phase: "checking" });
    let health: RuntimeHealth;
    try {
      health = { phase: "checked", result: await check() };
    } catch (error) {
      health = { phase: "failed", message: error instanceof Error ? error.message : String(error) };
    }
    if (isCurrent()) publish(health);
  };
}
