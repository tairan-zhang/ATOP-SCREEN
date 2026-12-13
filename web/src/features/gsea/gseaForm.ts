import type { GseaRunSettings } from "@atop-screen/ipc-contracts";
import { gseaDefaults, isRInteger, readSavedInputChecksum } from "../../domain/analysis-settings";

export type GseaDraft = { runName?: string; gmtPath: string; expectedInputSha256?: string; config: typeof gseaDefaults };

export function selectGseaInput(draft: GseaDraft, gmtPath: string, checksum?: unknown): GseaDraft {
  return { ...draft, gmtPath, expectedInputSha256: gmtPath ? readSavedInputChecksum(checksum) : undefined };
}

export function gseaSettingsIssue(config: GseaDraft["config"]) {
  if (!isRInteger(config.permutation_seed, 0)) return "Enter a valid whole-number permutation seed.";
  if (config.clp_by === "permute" && !isRInteger(config.clp_n_permutations, 1)) {
    return "Enter a positive whole-number permutation count.";
  }
  const cutoff = config.clp_pvalue_cutoff;
  if (!Number.isFinite(cutoff) || cutoff < 0 || cutoff > 1) return "Enter a P-value cutoff between 0 and 1.";
  const minimum = config.clp_min_gene_set_size;
  const maximum = config.max_gene_set_size;
  if (!isRInteger(minimum, 1) || !isRInteger(maximum, 1)) return "Enter positive whole-number gene-set sizes.";
  if (minimum > maximum) return "Minimum gene-set size cannot exceed the maximum.";
  return "";
}

export function createGseaDraft(saved: GseaRunSettings | null, checksum?: unknown): GseaDraft {
  const config = { ...gseaDefaults };
  for (const field of ["permutation_seed", "clp_n_permutations", "clp_pvalue_cutoff",
    "clp_min_gene_set_size", "max_gene_set_size"] as const) {
    const stored = saved?.config[field];
    if (typeof stored === "number" || (typeof stored === "string" && stored.trim())) {
      const value = Number(stored);
      if (Number.isFinite(value)) config[field] = value;
    }
  }
  if (saved?.config.clp_by === "permute") config.clp_by = "permute";
  if (typeof saved?.config.clp_seed_logical === "boolean") config.clp_seed_logical = saved.config.clp_seed_logical;
  return selectGseaInput({ gmtPath: "", config }, saved?.gmtPath ?? "", checksum);
}
