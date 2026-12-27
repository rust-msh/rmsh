//! Baseline persistence and the optional regression gate.

use std::collections::BTreeMap;
use std::path::Path;

use serde::{Deserialize, Serialize};

use crate::bench::metrics::RunMetrics;
use crate::bench::report::GateResult;

/// The baseline schema version.
pub const SCHEMA: u32 = 1;

/// The committed baseline: per (case, tool) reference metrics.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct Baseline {
    pub schema: u32,
    pub runs: BTreeMap<String, BaselineRun>,
}

/// The reference metrics of one (case, tool) run.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BaselineRun {
    pub time_min_ms: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub min_angle_deg: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub min_dihedral_deg: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub p95_radius_edge: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub sliver_fraction: Option<f64>,
}

/// The baseline key for a (case, tool) pair.
pub fn key(case: &str, tool: &str) -> String {
    format!("{case}/{tool}")
}

impl Baseline {
    /// Build a baseline from successful metrics.
    pub fn from_metrics(runs: &[(String, RunMetrics)]) -> Self {
        let mut map = BTreeMap::new();
        for (k, m) in runs {
            map.insert(
                k.clone(),
                BaselineRun {
                    time_min_ms: m.time_min_ms,
                    min_angle_deg: m.quality.min_angle_deg,
                    min_dihedral_deg: m.quality.min_dihedral_deg,
                    p95_radius_edge: m.quality.p95_radius_edge,
                    sliver_fraction: m.quality.sliver_fraction,
                },
            );
        }
        Baseline {
            schema: SCHEMA,
            runs: map,
        }
    }

    /// Load a baseline, with a hint when it is absent.
    pub fn load(path: &Path) -> Result<Self, String> {
        let text = std::fs::read_to_string(path).map_err(|e| {
            format!(
                "read baseline {}: {e} (create it with --update-baseline)",
                path.display()
            )
        })?;
        serde_json::from_str(&text).map_err(|e| format!("parse baseline {}: {e}", path.display()))
    }

    /// Write the baseline (creating the parent directory).
    pub fn save(&self, path: &Path) -> Result<(), String> {
        if let Some(parent) = path.parent() {
            std::fs::create_dir_all(parent)
                .map_err(|e| format!("create {}: {e}", parent.display()))?;
        }
        let text =
            serde_json::to_string_pretty(self).map_err(|e| format!("serialize baseline: {e}"))?;
        std::fs::write(path, text).map_err(|e| format!("write {}: {e}", path.display()))
    }

    /// Compare `runs` against the baseline. Only successful runs are gated.
    pub fn compare(
        &self,
        runs: &[(String, RunMetrics)],
        time_tol: f64,
        quality_tol: f64,
        strict: bool,
    ) -> GateResult {
        let mut regressions = Vec::new();
        let mut missing = Vec::new();
        for (k, m) in runs {
            let Some(base) = self.runs.get(k) else {
                if strict {
                    missing.push(k.clone());
                }
                continue;
            };
            if m.time_min_ms > base.time_min_ms * time_tol {
                regressions.push(format!(
                    "{k}: time {:.2}ms > {:.2}ms x {time_tol}",
                    m.time_min_ms, base.time_min_ms
                ));
            }
            if let (Some(cur), Some(b)) = (m.quality.min_angle_deg, base.min_angle_deg) {
                if cur < b * 0.9 {
                    regressions.push(format!("{k}: min_angle {cur:.3} < {b:.3} x 0.9"));
                }
            }
            if let (Some(cur), Some(b)) = (m.quality.min_dihedral_deg, base.min_dihedral_deg) {
                if cur < b - 1.0 {
                    regressions.push(format!("{k}: min_dihedral {cur:.3} < {b:.3} - 1deg"));
                }
            }
            if let (Some(cur), Some(b)) = (m.quality.p95_radius_edge, base.p95_radius_edge) {
                if cur > b * quality_tol {
                    regressions.push(format!(
                        "{k}: p95_radius_edge {cur:.3} > {b:.3} x {quality_tol}"
                    ));
                }
            }
            if let (Some(cur), Some(b)) = (m.quality.sliver_fraction, base.sliver_fraction) {
                if cur > b * 1.5 + 1.0e-3 {
                    regressions.push(format!(
                        "{k}: sliver_fraction {cur:.4} > {b:.4} x 1.5 + 1e-3"
                    ));
                }
            }
        }
        GateResult {
            passed: regressions.is_empty() && missing.is_empty(),
            regressions,
            missing,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bench::metrics::{Quality, RunMetrics};

    fn metrics(time: f64, min_dihedral: f64, p95: f64) -> RunMetrics {
        RunMetrics {
            time_min_ms: time,
            time_median_ms: time,
            nodes: 1,
            elements: 1,
            quality: Quality {
                elements: 1,
                min_angle_deg: None,
                min_dihedral_deg: Some(min_dihedral),
                p95_radius_edge: Some(p95),
                sliver_fraction: Some(0.0),
                total_area: None,
            },
            measured: None,
            error: None,
        }
    }

    #[test]
    fn gate_passes_within_tolerance() {
        let base = Baseline::from_metrics(&[(key("cube", "rmsh"), metrics(10.0, 10.0, 1.4))]);
        let gate = base.compare(
            &[(key("cube", "rmsh"), metrics(12.0, 9.5, 1.45))],
            1.25,
            1.1,
            false,
        );
        assert!(gate.passed, "{:?}", gate.regressions);
    }

    #[test]
    fn gate_flags_time_and_quality_regressions() {
        let base = Baseline::from_metrics(&[(key("cube", "rmsh"), metrics(10.0, 10.0, 1.4))]);
        let gate = base.compare(
            &[(key("cube", "rmsh"), metrics(20.0, 5.0, 2.0))],
            1.25,
            1.1,
            false,
        );
        assert!(!gate.passed);
        assert_eq!(gate.regressions.len(), 3);
    }

    #[test]
    fn strict_gate_flags_missing_runs() {
        let base = Baseline::default();
        let gate = base.compare(
            &[(key("cube", "rmsh"), metrics(1.0, 1.0, 1.0))],
            1.25,
            1.1,
            true,
        );
        assert!(!gate.passed);
        assert_eq!(gate.missing, vec![key("cube", "rmsh")]);
    }
}
