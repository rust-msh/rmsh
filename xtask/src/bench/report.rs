//! Report assembly and the JSON / CSV / Markdown writers.

use std::collections::BTreeMap;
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
    /// Per-tool fixed startup cost in milliseconds, measured on a trivial
    /// invocation. External wall times include this; the comparison section
    /// subtracts it.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub external_startup_ms: BTreeMap<String, f64>,
}

/// One registered case.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CaseRow {
    pub id: String,
    pub dim: u8,
    pub size: f64,
    pub expected_label: String,
    pub expected: f64,
    /// The prebuilt 3-D boundary's node count, when the case has one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub boundary_nodes: Option<usize>,
    /// The prebuilt 3-D boundary's face count.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub boundary_elements: Option<usize>,
    /// The time to build that boundary, in milliseconds (0 for 2-D).
    #[serde(default)]
    pub boundary_build_ms: f64,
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
    /// The measured fixed startup cost of the external tool, if any.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub startup_ms: Option<f64>,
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
pub fn metadata(
    reps: usize,
    timeout_secs: u64,
    time_tol: f64,
    quality_tol: f64,
    external_startup_ms: &BTreeMap<String, f64>,
) -> Metadata {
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
        external_startup_ms: external_startup_ms.clone(),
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
        std::fs::write(&path, text).map_err(|e| format!("write {}: {e}", path.display()))?;
        written.push((format, path));
    }
    Ok(written)
}

/// The flat CSV representation.
pub fn to_csv(report: &Report) -> String {
    let mut out = String::new();
    out.push_str(
        "case,tool,dim,status,time_min_ms,time_median_ms,startup_ms,nodes,elements,\
         min_angle_deg,min_dihedral_deg,p95_radius_edge,sliver_fraction,total_area,\
         measured,error,detail\n",
    );
    for row in &report.runs {
        let (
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
        ) = match &row.metrics {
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
            opt_f64(row.startup_ms),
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

    out.push_str("## Cases\n\n");
    out.push_str("| case | dim | target size | expected | boundary nodes | boundary faces | boundary build (ms) |\n");
    out.push_str("|---|---:|---:|---|---:|---:|---:|\n");
    for case in &report.cases {
        out.push_str(&format!(
            "| {} | {} | {:.3} | {} {:.4} | {} | {} | {} |\n",
            case.id,
            case.dim,
            case.size,
            case.expected_label,
            case.expected,
            case.boundary_nodes
                .map_or_else(|| "-".into(), |v| v.to_string()),
            case.boundary_elements
                .map_or_else(|| "-".into(), |v| v.to_string()),
            if case.boundary_nodes.is_some() {
                format!("{:.1}", case.boundary_build_ms)
            } else {
                "-".to_string()
            },
        ));
    }
    out.push_str(
        "\nThe boundary build is input preparation and is excluded from the run times\n\
         below; it is part of rmsh's front end (kernel tessellation + surface remesh)\n\
         and of the PLC the external tools consume.\n\n",
    );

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
            None => (
                String::new(),
                String::new(),
                String::new(),
                String::new(),
                String::new(),
            ),
        };
        out.push_str(&format!(
            "| {} | {} | {} | {} | {} | {} | {} | {} | {} |\n",
            row.case, row.tool, row.dim, row.status, time_min, time_med, elems, quality, error
        ));
    }

    out.push_str(&comparison_section(report));

    let problems: Vec<&RunRow> = report.runs.iter().filter(|r| r.status != "ok").collect();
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

/// A normalized rmsh-vs-external summary.
///
/// Each rmsh product path is paired with the external tool that implements
/// the same algorithm family (Delaunay, Frontal, HXT). TetGen is added as a
/// second peer for the Delaunay family (constrained Delaunay refinement).
///
/// External tools are separate processes, so their wall time is dominated by
/// startup on small cases (gmsh is ~107 ms on this machine). `end-to-end` is
/// the raw peer time over the rmsh time; `net` subtracts the measured fixed
/// cost but is only shown when the meshing itself is at least 5% of the
/// peer's run, otherwise it is flagged `startup-dominated` (the subtraction
/// is below the measurement noise). Quality is the 95th-percentile
/// radius-edge ratio (lower is better).
fn comparison_section(report: &Report) -> String {
    struct Pair {
        case: String,
        rmsh_tool: String,
        rmsh_ms: f64,
        rmsh_elems: usize,
        peer_tool: String,
        peer_raw: f64,
        peer_startup: f64,
        peer_net: f64,
        peer_elems: usize,
        end_to_end: f64,
        net_speedup: Option<f64>,
        rmsh_p95: Option<f64>,
        peer_p95: Option<f64>,
    }

    /// The external peers of an rmsh product path, in display order.
    fn peers(tool: &str) -> &'static [&'static str] {
        match tool {
            "rmsh-frontal-delaunay-2d" => &["gmsh", "triangle"],
            "rmsh-delaunay-3d" => &["gmsh", "tetgen"],
            "rmsh-frontal-3d" => &["gmsh-frontal"],
            "rmsh-hxt-3d" => &["gmsh-hxt", "gmsh-pdel3d"],
            _ => &[],
        }
    }

    fn find<'a>(report: &'a Report, case: &str, tool: &str) -> Option<&'a RunRow> {
        report
            .runs
            .iter()
            .find(|r| r.case == case && r.tool == tool && r.status == "ok")
    }

    let mut pairs = Vec::new();
    for case in &report.cases {
        for rmsh_tool in [
            "rmsh-frontal-delaunay-2d",
            "rmsh-delaunay-3d",
            "rmsh-frontal-3d",
            "rmsh-hxt-3d",
        ] {
            let Some(rmsh_row) = find(report, &case.id, rmsh_tool) else {
                continue;
            };
            let Some(rmsh_metrics) = rmsh_row.metrics.as_ref() else {
                continue;
            };
            for peer_tool in peers(rmsh_tool) {
                let Some(peer_row) = find(report, &case.id, peer_tool) else {
                    continue;
                };
                let Some(peer_metrics) = peer_row.metrics.as_ref() else {
                    continue;
                };
                let rmsh_ms = rmsh_metrics.time_min_ms;
                let peer_raw = peer_metrics.time_min_ms;
                let peer_startup = peer_row.startup_ms.unwrap_or(0.0);
                let peer_net = (peer_raw - peer_startup).max(0.0);
                // End-to-end: the peer is a separate process, so its wall
                // time includes startup; >1 means rmsh is faster.
                let end_to_end = peer_raw / rmsh_ms.max(1.0e-9);
                // Meshing-only: only meaningful when the meshing is a real
                // share of the peer's run (the subtraction is then above the
                // run-to-run noise).
                let net_speedup = (peer_net >= 0.05 * peer_raw && peer_net > 0.05)
                    .then(|| peer_net / rmsh_ms.max(1.0e-9));
                pairs.push(Pair {
                    case: case.id.clone(),
                    rmsh_tool: rmsh_row.tool.clone(),
                    rmsh_ms,
                    rmsh_elems: rmsh_metrics.elements,
                    peer_tool: peer_row.tool.clone(),
                    peer_raw,
                    peer_startup,
                    peer_net,
                    peer_elems: peer_metrics.elements,
                    end_to_end,
                    net_speedup,
                    rmsh_p95: rmsh_metrics.quality.p95_radius_edge,
                    peer_p95: peer_metrics.quality.p95_radius_edge,
                });
            }
        }
    }

    if pairs.is_empty() {
        return String::new();
    }

    let mut out = String::new();
    out.push_str("\n## Head-to-head (startup-adjusted)\n\n");
    out.push_str(
        "Times exclude the boundary build (see Cases). `end-to-end` = peer raw / rmsh\n\
         (>1: rmsh is faster). `net` subtracts the peer's measured startup and is\n\
         shown only when meshing is at least 5% of the peer's run; otherwise it is\n\
         `startup-dominated` and the subtraction is below the run-to-run noise.\n\n",
    );
    out.push_str("| case | rmsh path | ms | elems | peer | raw ms | startup ms | net ms | peer elems | end-to-end | net (meshing) | p95 rmsh | p95 peer | p95 ratio |\n");
    out.push_str("|---|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n");
    let mut end_to_ends = Vec::new();
    let mut net_speedups = Vec::new();
    let mut ratios = Vec::new();
    for pair in &pairs {
        end_to_ends.push(pair.end_to_end);
        if let Some(value) = pair.net_speedup {
            net_speedups.push(value);
        }
        let ratio = match (pair.rmsh_p95, pair.peer_p95) {
            (Some(rmsh), Some(peer)) if rmsh > 0.0 => Some(peer / rmsh),
            _ => None,
        };
        if let Some(ratio) = ratio {
            ratios.push(ratio);
        }
        out.push_str(&format!(
            "| {} | {} | {:.2} | {} | {} | {:.2} | {:.1} | {:.2} | {} | {:.2}x | {} | {} | {} | {} |\n",
            pair.case,
            pair.rmsh_tool,
            pair.rmsh_ms,
            pair.rmsh_elems,
            pair.peer_tool,
            pair.peer_raw,
            pair.peer_startup,
            pair.peer_net,
            pair.peer_elems,
            pair.end_to_end,
            pair.net_speedup.map_or_else(
                || "startup-dominated".into(),
                |v| format!("{v:.2}x"),
            ),
            pair.rmsh_p95.map_or_else(|| "-".into(), |v| format!("{v:.3}")),
            pair.peer_p95.map_or_else(|| "-".into(), |v| format!("{v:.3}")),
            ratio.map_or_else(|| "-".into(), |v| format!("{v:.2}x")),
        ));
    }
    let net_summary = if net_speedups.is_empty() {
        format!(
            "Meshing-only speedup is not measurable on any of the {} pairs (all are \
             startup-dominated).",
            pairs.len()
        )
    } else {
        format!(
            "Meshing-only speedup is measurable on {} of {} pairs: median {:.2}x.",
            net_speedups.len(),
            pairs.len(),
            median(&net_speedups).unwrap_or(f64::NAN),
        )
    };
    out.push_str(&format!(
        "\nMedian over the {} product-path pairs: end-to-end {:.2}x (>1: rmsh faster), p95 \
         ratio {:.2}x (>1: rmsh has the better radius-edge quality). {net_summary}\n",
        pairs.len(),
        median(&end_to_ends).unwrap_or(f64::NAN),
        median(&ratios).unwrap_or(f64::NAN),
    ));

    let startups: Vec<String> = report
        .metadata
        .external_startup_ms
        .iter()
        .map(|(tool, ms)| format!("{tool} {ms:.1} ms"))
        .collect();
    if !startups.is_empty() {
        out.push_str(&format!(
            "\nMeasured fixed startup: {}.\n",
            startups.join(", ")
        ));
    }
    out
}

fn median(values: &[f64]) -> Option<f64> {
    if values.is_empty() {
        return None;
    }
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);
    let mid = sorted.len() / 2;
    Some(if sorted.len() % 2 == 1 {
        sorted[mid]
    } else {
        (sorted[mid - 1] + sorted[mid]) * 0.5
    })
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
                external_startup_ms: BTreeMap::new(),
            },
            cases: vec![CaseRow {
                id: "cube".into(),
                dim: 3,
                size: 0.4,
                expected_label: "volume".into(),
                expected: 1.0,
                boundary_nodes: Some(14),
                boundary_elements: Some(24),
                boundary_build_ms: 0.5,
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
                startup_ms: None,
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
    fn comparison_subtracts_external_startup() {
        let mut report = sample_report();
        report.runs[0].metrics.as_mut().unwrap().time_min_ms = 10.0;
        report.runs[0]
            .metrics
            .as_mut()
            .unwrap()
            .quality
            .p95_radius_edge = Some(2.0);
        let mut external = report.runs[0].clone();
        external.tool = "gmsh".into();
        external.startup_ms = Some(100.0);
        let metrics = external.metrics.as_mut().unwrap();
        metrics.time_min_ms = 110.0;
        metrics.quality.p95_radius_edge = Some(1.0);
        report.runs.push(external);

        let md = to_markdown(&report);
        assert!(md.contains("## Head-to-head (startup-adjusted)"), "{md}");
        // 110 ms - 100 ms startup = 10 ms net; 10 / 10 = 1.00x meshing speedup.
        assert!(md.contains("| cube | rmsh-delaunay-3d | 10.00 | 5 | gmsh | 110.00 | 100.0 | 10.00 | 5 | 11.00x | 1.00x | 2.000 | 1.000 | 0.50x |"), "{md}");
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
