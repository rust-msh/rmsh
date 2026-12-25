//! Report assembly and the JSON / CSV / Markdown writers.

use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::{SystemTime, UNIX_EPOCH};

use serde::{Deserialize, Serialize};

use crate::Format;
use crate::bench::metrics::RunMetrics;

/// The report schema version.
pub const SCHEMA: u32 = 1;

/// A complete benchmark report.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Report {
    pub schema: u32,
    pub generated_at: String,
    pub metadata: Metadata,
    pub cases: Vec<CaseRow>,
    pub runs: Vec<RunRow>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gate: Option<GateResult>,
}

/// Build environment and parameters.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Metadata {
    pub git_rev: Option<String>,
    pub git_branch: Option<String>,
    pub dirty: Option<bool>,
    pub rustc: Option<String>,
    pub os: String,
    pub arch: String,
    pub parallelism: usize,
    pub profile: String,
    pub reps: usize,
    pub timeout_secs: u64,
    pub time_tol: f64,
    pub quality_tol: f64,
}

/// One registered case.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CaseRow {
    pub id: String,
    pub dim: u8,
    pub size: f64,
    pub expected_label: String,
    pub expected: f64,
}

/// One (case, implementation) result.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RunRow {
    pub case: String,
    pub tool: String,
    pub dim: u8,
    /// `ok`, `error`, or `skipped`.
    pub status: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub detail: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub metrics: Option<RunMetrics>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub notes: Vec<String>,
}

/// The result of a `--gate` comparison.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GateResult {
    pub passed: bool,
    pub regressions: Vec<String>,
    pub missing: Vec<String>,
}

/// Gather the build/run metadata.
pub fn metadata(reps: usize, timeout_secs: u64, time_tol: f64, quality_tol: f64) -> Metadata {
    Metadata {
        git_rev: command_line("git", &["rev-parse", "HEAD"]),
        git_branch: command_line("git", &["rev-parse", "--abbrev-ref", "HEAD"]),
        dirty: command_line("git", &["status", "--porcelain"]).map(|s| !s.trim().is_empty()),
        rustc: command_line("rustc", &["--version"]),
        os: std::env::consts::OS.to_string(),
        arch: std::env::consts::ARCH.to_string(),
        parallelism: std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(1),
        profile: if cfg!(debug_assertions) {
            "debug".to_string()
        } else {
            "release".to_string()
        },
        reps,
        timeout_secs,
        time_tol,
        quality_tol,
    }
}

/// The current time as an ISO-8601 UTC string.
pub fn now_iso8601() -> String {
    let secs = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0);
    let days = (secs / 86_400) as i64;
    let rem = secs % 86_400;
    let (year, month, day) = civil_from_days(days);
    format!(
        "{year:04}-{month:02}-{day:02}T{:02}:{:02}:{:02}Z",
        rem / 3600,
        (rem % 3600) / 60,
        rem % 60
    )
}

/// Howard Hinnant's `civil_from_days`.
fn civil_from_days(z: i64) -> (i64, u32, u32) {
    let z = z + 719_468;
    let era = if z >= 0 { z } else { z - 146_096 } / 146_097;
    let doe = (z - era * 146_097) as u64;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let y = yoe as i64 + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = (doy - (153 * mp + 2) / 5 + 1) as u32;
    let m = if mp < 10 { mp + 3 } else { mp - 9 } as u32;
    (if m <= 2 { y + 1 } else { y }, m, d)
}

fn command_line(program: &str, args: &[&str]) -> Option<String> {
    let output = Command::new(program).args(args).output().ok()?;
    if !output.status.success() {
        return None;
    }
    let text = String::from_utf8_lossy(&output.stdout).trim().to_string();
    (!text.is_empty()).then_some(text)
}

/// Write the selected report formats into `dir`; returns the written paths.
pub fn write(
    report: &Report,
    dir: &Path,
    formats: &[Format],
) -> Result<Vec<(Format, PathBuf)>, String> {
    std::fs::create_dir_all(dir)
        .map_err(|e| format!("create report directory {}: {e}", dir.display()))?;
    let mut written = Vec::new();
    for &format in formats {
        let path = dir.join(format.file_name());
        let text = match format {
            Format::Json => {
                serde_json::to_string_pretty(report).map_err(|e| format!("JSON: {e}"))?
            }
            Format::Csv => to_csv(report),
            Format::Markdown => to_markdown(report),
        };
        std::fs::write(&path, text)
            .map_err(|e| format!("write {}: {e}", path.display()))?;
        written.push((format, path));
    }
    Ok(written)
}

/// The flat CSV representation.
pub fn to_csv(report: &Report) -> String {
    let mut out = String::new();
    out.push_str(
        "case,tool,dim,status,time_min_ms,time_median_ms,nodes,elements,\
         min_angle_deg,min_dihedral_deg,p95_radius_edge,sliver_fraction,total_area,\
         measured,error,detail\n",
    );
    for row in &report.runs {
        let (time_min, time_med, nodes, elements, min_angle, min_dihedral, p95, sliver, area, measured, error) =
            match &row.metrics {
                Some(m) => (
                    opt_f64(Some(m.time_min_ms)),
                    opt_f64(Some(m.time_median_ms)),
                    m.nodes.to_string(),
                    m.elements.to_string(),
                    opt_f64(m.quality.min_angle_deg),
                    opt_f64(m.quality.min_dihedral_deg),
                    opt_f64(m.quality.p95_radius_edge),
                    opt_f64(m.quality.sliver_fraction),
                    opt_f64(m.quality.total_area),
                    opt_f64(m.measured),
                    opt_f64(m.error),
                ),
                None => (
                    String::new(),
                    String::new(),
                    String::new(),
                    String::new(),
                    String::new(),
                    String::new(),
                    String::new(),
                    String::new(),
                    String::new(),
                    String::new(),
                    String::new(),
                ),
            };
        let fields = [
            row.case.clone(),
            row.tool.clone(),
            row.dim.to_string(),
            row.status.clone(),
            time_min,
            time_med,
            nodes,
            elements,
            min_angle,
            min_dihedral,
            p95,
            sliver,
            area,
            measured,
            error,
            row.detail.clone().unwrap_or_default(),
        ];
        out.push_str(
            &fields
                .iter()
                .map(|f| csv_field(f))
                .collect::<Vec<_>>()
                .join(","),
        );
        out.push('\n');
    }
    out
}

/// The human-readable Markdown report.
pub fn to_markdown(report: &Report) -> String {
    let mut out = String::new();
    out.push_str("# rmsh mesh benchmark\n\n");
    out.push_str(&format!("- generated: {}\n", report.generated_at));
    out.push_str(&format!(
        "- git: {} ({}){}\n",
        report.metadata.git_rev.as_deref().unwrap_or("unknown"),
        report.metadata.git_branch.as_deref().unwrap_or("unknown"),
        if report.metadata.dirty == Some(true) {
            " [dirty]"
        } else {
            ""
        }
    ));
    out.push_str(&format!(
        "- rustc: {}\n",
        report.metadata.rustc.as_deref().unwrap_or("unknown")
    ));
    out.push_str(&format!(
        "- profile: {} | os: {} | arch: {} | parallelism: {}\n",
        report.metadata.profile,
        report.metadata.os,
        report.metadata.arch,
        report.metadata.parallelism
    ));
    out.push_str(&format!(
        "- reps: {} | timeout: {}s | tolerances: time {}x, quality {}x\n\n",
        report.metadata.reps,
        report.metadata.timeout_secs,
        report.metadata.time_tol,
        report.metadata.quality_tol
    ));

    out.push_str("| case | tool | dim | status | time min (ms) | time med (ms) | elems | quality | error |\n");
    out.push_str("|---|---|---:|---|---:|---:|---:|---|---:|\n");
    for row in &report.runs {
        let (time_min, time_med, elems, quality, error) = match &row.metrics {
            Some(m) => (
                format!("{:.2}", m.time_min_ms),
                format!("{:.2}", m.time_median_ms),
                m.elements.to_string(),
                quality_summary(m),
                m.error.map(|e| format!("{:.2e}", e)).unwrap_or_default(),
            ),
            None => (String::new(), String::new(), String::new(), String::new(), String::new()),
        };
        out.push_str(&format!(
            "| {} | {} | {} | {} | {} | {} | {} | {} | {} |\n",
            row.case, row.tool, row.dim, row.status, time_min, time_med, elems, quality, error
        ));
    }

    let problems: Vec<&RunRow> = report
        .runs
        .iter()
        .filter(|r| r.status != "ok")
        .collect();
    if !problems.is_empty() {
        out.push_str("\n## Skipped / errors\n\n");
        for row in problems {
            out.push_str(&format!(
                "- {} / {}: {} {}\n",
                row.case,
                row.tool,
                row.status,
                row.detail.as_deref().unwrap_or("")
            ));
        }
    }

    if let Some(gate) = &report.gate {
        out.push_str("\n## Gate\n\n");
        out.push_str(&format!("passed: {}\n", gate.passed));
        for regression in &gate.regressions {
            out.push_str(&format!("- REGRESSED: {regression}\n"));
        }
        for missing in &gate.missing {
            out.push_str(&format!("- MISSING: {missing}\n"));
        }
    }
    out
}

fn quality_summary(m: &RunMetrics) -> String {
    let q = &m.quality;
    let mut parts = Vec::new();
    if let Some(v) = q.min_angle_deg {
        parts.push(format!("min_angle={v:.3}"));
    }
    if let Some(v) = q.min_dihedral_deg {
        parts.push(format!("min_dih={v:.3}"));
    }
    if let Some(v) = q.p95_radius_edge {
        parts.push(format!("p95_re={v:.3}"));
    }
    if let Some(v) = q.sliver_fraction {
        parts.push(format!("sliver={v:.4}"));
    }
    parts.join(" ")
}

fn opt_f64(value: Option<f64>) -> String {
    match value {
        Some(v) if v.is_finite() => format!("{v:.6}"),
        Some(_) => "inf".to_string(),
        None => String::new(),
    }
}

fn csv_field(value: &str) -> String {
    if value.contains(',') || value.contains('"') || value.contains('\n') {
        format!("\"{}\"", value.replace('"', "\"\""))
    } else {
        value.to_string()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bench::metrics::Quality;

    fn sample_report() -> Report {
        Report {
            schema: SCHEMA,
            generated_at: "2026-01-02T03:04:05Z".into(),
            metadata: Metadata {
                git_rev: Some("abc".into()),
                git_branch: Some("main".into()),
                dirty: Some(false),
                rustc: Some("rustc 1.85".into()),
                os: "windows".into(),
                arch: "x86_64".into(),
                parallelism: 8,
                profile: "release".into(),
                reps: 3,
                timeout_secs: 300,
                time_tol: 1.25,
                quality_tol: 1.1,
            },
            cases: vec![CaseRow {
                id: "cube".into(),
                dim: 3,
                size: 0.4,
                expected_label: "volume".into(),
                expected: 1.0,
            }],
            runs: vec![RunRow {
                case: "cube".into(),
                tool: "rmsh-delaunay-3d".into(),
                dim: 3,
                status: "ok".into(),
                detail: None,
                metrics: Some(RunMetrics {
                    time_min_ms: 12.5,
                    time_median_ms: 13.0,
                    nodes: 10,
                    elements: 5,
                    quality: Quality {
                        elements: 5,
                        min_angle_deg: None,
                        min_dihedral_deg: Some(12.0),
                        p95_radius_edge: Some(1.4),
                        sliver_fraction: Some(0.0),
                        total_area: None,
                    },
                    measured: Some(1.0),
                    error: Some(0.0),
                }),
                notes: vec![],
            }],
            gate: None,
        }
    }

    #[test]
    fn csv_has_a_header_and_one_row() {
        let csv = to_csv(&sample_report());
        let lines: Vec<&str> = csv.lines().collect();
        assert_eq!(lines.len(), 2);
        assert!(lines[0].starts_with("case,tool,dim,status"));
        assert!(lines[1].starts_with("cube,rmsh-delaunay-3d,3,ok,12.500000"));
    }

    #[test]
    fn markdown_has_a_table_and_metadata() {
        let md = to_markdown(&sample_report());
        assert!(md.contains("# rmsh mesh benchmark"));
        assert!(md.contains("| cube | rmsh-delaunay-3d | 3 | ok |"));
        assert!(md.contains("min_dih=12.000"));
    }

    #[test]
    fn json_round_trips() {
        let report = sample_report();
        let text = serde_json::to_string(&report).unwrap();
        let back: Report = serde_json::from_str(&text).unwrap();
        assert_eq!(back.runs.len(), 1);
        assert_eq!(back.runs[0].tool, "rmsh-delaunay-3d");
    }

    #[test]
    fn iso8601_formats_a_known_instant() {
        // 2026-01-02T03:04:05Z
        let secs = 1_767_323_045;
        let days = (secs / 86_400) as i64;
        let rem = secs % 86_400;
        let (y, m, d) = civil_from_days(days);
        assert_eq!((y, m, d), (2026, 1, 2));
        assert_eq!((rem / 3600, (rem % 3600) / 60, rem % 60), (3, 4, 5));
    }
}
