//! The `bench` command: orchestrate the case registry, the rmsh runners and
//! the external tool adapters, then write reports and optionally gate.

pub mod baseline;
pub mod case;
pub mod metrics;
pub mod report;
pub mod runner;
pub mod tools;

use std::collections::BTreeMap;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

use crate::bench::case::Case;
use crate::bench::metrics::RunMetrics;
use crate::{BenchArgs, EXIT_OK, EXIT_REGRESSION, EXIT_RUNTIME};

/// Run `bench`, mapping failures to the runtime exit code.
pub fn run(args: BenchArgs, out: &mut dyn Write, err: &mut dyn Write) -> i32 {
    match execute(args, out) {
        Ok(code) => code,
        Err(message) => {
            let _ = writeln!(err, "xtask bench: {message}");
            EXIT_RUNTIME
        }
    }
}

fn execute(args: BenchArgs, out: &mut dyn Write) -> Result<i32, String> {
    for filter in &args.cases {
        if filter != "all" && case::CaseId::parse(filter).is_none() {
            let known: Vec<&str> = case::CaseId::ALL.iter().map(|id| id.as_str()).collect();
            return Err(format!(
                "unknown case {filter:?} (known: {})",
                known.join(", ")
            ));
        }
    }
    let mut cases: Vec<Case> = case::all();
    if let Some(size) = args.size {
        if !matches!(size.partial_cmp(&0.0), Some(std::cmp::Ordering::Greater)) {
            return Err("--size must be positive".to_string());
        }
        for case in &mut cases {
            case.size = size;
        }
    }
    let cases: Vec<Case> = cases
        .into_iter()
        .filter(|c| case_selected(c, &args.cases))
        .collect();

    // Build each case's closed boundary once, outside the timed regions, so
    // the reported times measure meshing only. The build cost and resolution
    // are reported separately in the case table.
    let mut surfaces: BTreeMap<case::CaseId, Option<rmsh_model::Mesh>> = BTreeMap::new();
    let mut boundary_build_ms: BTreeMap<case::CaseId, f64> = BTreeMap::new();
    for case in &cases {
        let (surface, build_ms) = if case.dim == 3 {
            let start = Instant::now();
            let surface = case.surface();
            (surface, start.elapsed().as_secs_f64() * 1000.0)
        } else {
            (None, 0.0)
        };
        surfaces.insert(case.id, surface);
        boundary_build_ms.insert(case.id, build_ms);
    }

    let mut discovered: Vec<(Box<dyn tools::ToolAdapter>, tools::ToolBinary)> = Vec::new();
    for adapter in tools::all() {
        if let Some(bin) = adapter.discover() {
            discovered.push((adapter, bin));
        }
    }

    let known_tools = [
        "rmsh-frontal-delaunay-2d",
        "rmsh-mesh-polygon",
        "rmsh-delaunay-3d",
        "rmsh-frontal-3d",
        "rmsh-hxt-3d",
        "rmsh-delaunay-3d-raw",
        "rmsh-frontal-3d-raw",
        "rmsh-hxt-3d-raw",
        "rmsh-delaunay-3d-optimized",
        "rmsh-frontal-3d-optimized",
        "rmsh-hxt-3d-optimized",
        "gmsh",
        "gmsh-frontal",
        "gmsh-hxt",
        "gmsh-pdel3d",
        "tetgen",
        "mmg",
        "netgen",
        "triangle",
    ];
    for filter in &args.tools {
        if filter == "all" || filter == "rmsh" {
            continue;
        }
        if !known_tools.contains(&filter.as_str()) {
            return Err(format!("unknown tool {filter:?}"));
        }
    }

    if args.list {
        writeln!(out, "cases:").map_err(|e| e.to_string())?;
        for case in &cases {
            writeln!(
                out,
                "  {:<16} dim={} size={}",
                case.id.as_str(),
                case.dim,
                case.size
            )
            .map_err(|e| e.to_string())?;
        }
        writeln!(out, "tools:").map_err(|e| e.to_string())?;
        for (adapter, bin) in &discovered {
            writeln!(
                out,
                "  {:<14} {}  {}",
                adapter.id(),
                bin.version,
                bin.path.display()
            )
            .map_err(|e| e.to_string())?;
        }
        for adapter in tools::all() {
            if !discovered.iter().any(|(d, _)| d.id() == adapter.id()) {
                writeln!(out, "  {:<14} (not found)", adapter.id()).map_err(|e| e.to_string())?;
            }
        }
        return Ok(EXIT_OK);
    }

    // The fixed startup cost is a property of the executable, not the
    // adapter variant, so probe each distinct binary once. Done after
    // `--list` so listing stays cheap.
    let startup_ms = measure_startup(&discovered, args.timeout_secs);

    let mut rows: Vec<report::RunRow> = Vec::new();
    let mut ok_metrics: Vec<(String, RunMetrics)> = Vec::new();

    for case in &cases {
        for algo in runner::RmshAlgo::for_case(case) {
            if !tool_selected(algo.id(), &args.tools) {
                continue;
            }
            let key = baseline::key(case.id.as_str(), algo.id());
            if args.verbose {
                let _ = writeln!(out, "run {key}");
            }
            let surface = surfaces.get(&case.id).and_then(|s| s.as_ref());
            match runner::run_rmsh(algo, case, surface, args.reps) {
                Ok(m) => {
                    ok_metrics.push((key, m.clone()));
                    rows.push(ok_row(case, algo.id(), m, Vec::new(), None));
                }
                Err(e) => rows.push(error_row(case, algo.id(), e)),
            }
        }
    }

    for (adapter, bin) in &discovered {
        if !tool_selected(adapter.id(), &args.tools) {
            continue;
        }
        for case in &cases {
            if !adapter.supported_dims().contains(&case.dim) {
                continue;
            }
            if !case.external_supported() {
                rows.push(report::RunRow {
                    case: case.id.as_str().to_string(),
                    tool: adapter.id().to_string(),
                    dim: case.dim,
                    status: "skipped".to_string(),
                    detail: Some("case has no CAD description for external tools".to_string()),
                    metrics: None,
                    startup_ms: None,
                    notes: Vec::new(),
                });
                continue;
            }
            let key = baseline::key(case.id.as_str(), adapter.id());
            let workdir = workdir_for(&key);
            if let Err(e) = std::fs::create_dir_all(&workdir) {
                rows.push(error_row(
                    case,
                    adapter.id(),
                    format!("create workdir: {e}"),
                ));
                continue;
            }
            if args.verbose {
                let _ = writeln!(out, "run {key} ({})", bin.version);
            }
            let surface = surfaces.get(&case.id).and_then(|s| s.as_ref());
            match run_external(adapter.as_ref(), bin, case, surface, &args, &workdir) {
                Ok((m, notes)) => {
                    ok_metrics.push((key.clone(), m.clone()));
                    let startup = startup_ms.get(adapter.id()).copied();
                    rows.push(ok_row(case, adapter.id(), m, notes, startup));
                }
                Err(e) => rows.push(error_row(case, adapter.id(), e)),
            }
            if args.keep {
                let _ = writeln!(out, "kept workdir {}", workdir.display());
            } else {
                let _ = std::fs::remove_dir_all(&workdir);
            }
        }
    }

    for adapter in tools::all() {
        if !tool_selected(adapter.id(), &args.tools) {
            continue;
        }
        if discovered.iter().any(|(d, _)| d.id() == adapter.id()) {
            continue;
        }
        rows.push(report::RunRow {
            case: "-".into(),
            tool: adapter.id().to_string(),
            dim: 0,
            status: "skipped".into(),
            detail: Some("not installed".into()),
            metrics: None,
            startup_ms: None,
            notes: Vec::new(),
        });
    }

    let gate = if args.gate {
        let base = baseline::Baseline::load(&args.baseline)?;
        // Quality is deterministic enough to compare across machines; wall
        // time is not, so --quality-only disables the time half of the gate.
        let time_tol = if args.quality_only {
            f64::INFINITY
        } else {
            args.time_tol
        };
        Some(base.compare(&ok_metrics, time_tol, args.quality_tol, args.strict))
    } else {
        None
    };

    let report = report::Report {
        schema: report::SCHEMA,
        generated_at: report::now_iso8601(),
        metadata: report::metadata(
            args.reps,
            args.timeout_secs,
            args.time_tol,
            args.quality_tol,
            &startup_ms,
        ),
        cases: cases
            .iter()
            .map(|c| {
                let boundary = surfaces.get(&c.id).and_then(|s| s.as_ref());
                report::CaseRow {
                    id: c.id.as_str().to_string(),
                    dim: c.dim,
                    size: c.size,
                    expected_label: c.expected.label().to_string(),
                    expected: c.expected_value(),
                    boundary_nodes: boundary.map(|s| s.nodes.len()),
                    boundary_elements: boundary.map(|s| s.elements.len()),
                    boundary_build_ms: boundary_build_ms.get(&c.id).copied().unwrap_or(0.0),
                }
            })
            .collect(),
        runs: rows,
        gate: gate.clone(),
    };
    let written = report::write(&report, &args.out_dir, &args.formats)?;
    for (_, path) in &written {
        let _ = writeln!(out, "wrote {}", path.display());
    }

    if args.update_baseline {
        baseline::Baseline::from_metrics(&ok_metrics).save(&args.baseline)?;
        let _ = writeln!(out, "wrote baseline {}", args.baseline.display());
    }

    if cfg!(debug_assertions) {
        let _ = writeln!(
            out,
            "note: debug build; timings are not meaningful (use `cargo xtask-release bench`)"
        );
    }

    match gate {
        None => Ok(EXIT_OK),
        Some(gate) if gate.passed => {
            let _ = writeln!(out, "gate: passed");
            Ok(EXIT_OK)
        }
        Some(gate) => {
            for regression in &gate.regressions {
                let _ = writeln!(out, "REGRESSED: {regression}");
            }
            for missing in &gate.missing {
                let _ = writeln!(out, "MISSING: {missing}");
            }
            let _ = writeln!(out, "gate: FAILED");
            Ok(EXIT_REGRESSION)
        }
    }
}

fn run_external(
    adapter: &dyn tools::ToolAdapter,
    bin: &tools::ToolBinary,
    case: &Case,
    surface: Option<&rmsh_model::Mesh>,
    args: &BenchArgs,
    workdir: &Path,
) -> Result<(RunMetrics, Vec<String>), String> {
    let n = args.reps.max(1);
    let mut times = Vec::with_capacity(n);
    let mut last: Option<tools::AdapterOutput> = None;
    for _ in 0..n {
        let start = Instant::now();
        let output = adapter
            .run(
                bin,
                case,
                surface,
                Duration::from_secs(args.timeout_secs),
                workdir,
            )
            .map_err(|e| e.to_string())?;
        times.push(start.elapsed().as_secs_f64() * 1000.0);
        last = Some(output);
    }
    let (min, median) = metrics::min_median(&times);
    let output = last.ok_or("the tool produced no output")?;
    let measured = metrics::measure(&output.mesh, case.dim, case.expected_value(), min, median);
    Ok((measured, output.notes))
}

fn case_selected(case: &Case, filters: &[String]) -> bool {
    filters.is_empty() || filters.iter().any(|f| f == "all" || f == case.id.as_str())
}

fn tool_selected(id: &str, filters: &[String]) -> bool {
    filters.is_empty()
        || filters
            .iter()
            .any(|f| f == "all" || f == id || (f == "rmsh" && id.starts_with("rmsh-")))
}

fn workdir_for(key: &str) -> PathBuf {
    let safe: String = key
        .chars()
        .map(|c| if c.is_ascii_alphanumeric() { c } else { '_' })
        .collect();
    std::env::temp_dir().join(format!("rmsh-bench-{}-{safe}", std::process::id()))
}

fn measure_startup(
    discovered: &[(Box<dyn tools::ToolAdapter>, tools::ToolBinary)],
    timeout_secs: u64,
) -> BTreeMap<String, f64> {
    let mut out = BTreeMap::new();
    let mut probed: BTreeMap<PathBuf, f64> = BTreeMap::new();
    let dir = std::env::temp_dir().join(format!("rmsh-bench-startup-{}", std::process::id()));
    let _ = std::fs::create_dir_all(&dir);
    for (adapter, bin) in discovered {
        let value = match probed.get(&bin.path) {
            Some(value) => Some(*value),
            None => {
                let value = adapter.startup(bin, Duration::from_secs(timeout_secs.max(1)), &dir);
                if let Some(value) = value {
                    probed.insert(bin.path.clone(), value);
                }
                value
            }
        };
        if let Some(value) = value {
            out.insert(adapter.id().to_string(), value);
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
    out
}

fn ok_row(
    case: &Case,
    tool: &str,
    m: RunMetrics,
    notes: Vec<String>,
    startup_ms: Option<f64>,
) -> report::RunRow {
    report::RunRow {
        case: case.id.as_str().to_string(),
        tool: tool.to_string(),
        dim: case.dim,
        status: "ok".to_string(),
        detail: None,
        metrics: Some(m),
        startup_ms,
        notes,
    }
}

fn error_row(case: &Case, tool: &str, detail: String) -> report::RunRow {
    report::RunRow {
        case: case.id.as_str().to_string(),
        tool: tool.to_string(),
        dim: case.dim,
        status: "error".to_string(),
        detail: Some(detail),
        metrics: None,
        startup_ms: None,
        notes: Vec::new(),
    }
}
