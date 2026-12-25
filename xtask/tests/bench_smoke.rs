//! End-to-end smoke tests for the benchmark harness.

use std::path::PathBuf;

fn temp_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "rmsh-xtask-smoke-{name}-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    dir
}

fn run_bench(out: &PathBuf, case: &str, tool: &str) -> (i32, String) {
    let argv: Vec<String> = vec![
        "xtask".into(),
        "bench".into(),
        "--case".into(),
        case.into(),
        "--tool".into(),
        tool.into(),
        "--reps".into(),
        "1".into(),
        "--out".into(),
        out.to_string_lossy().into_owned(),
    ];
    let mut stdout = Vec::new();
    let mut stderr = Vec::new();
    let code = xtask::run(&argv, &mut stdout, &mut stderr);
    (
        code,
        format!(
            "stdout: {}\nstderr: {}",
            String::from_utf8_lossy(&stdout),
            String::from_utf8_lossy(&stderr)
        ),
    )
}

#[test]
fn rmsh_cube_writes_three_reports_and_ok_metrics() {
    let out = temp_dir("rmsh-cube");
    let (code, detail) = run_bench(&out, "cube", "rmsh-delaunay-3d");
    assert_eq!(code, 0, "{detail}");
    for name in ["bench-report.json", "bench-report.csv", "bench-report.md"] {
        assert!(out.join(name).is_file(), "missing {name}");
    }
    let json = std::fs::read_to_string(out.join("bench-report.json")).unwrap();
    let value: serde_json::Value = serde_json::from_str(&json).unwrap();
    let run = &value["runs"][0];
    assert_eq!(run["status"], "ok", "{detail}");
    let measured = run["metrics"]["measured"].as_f64().unwrap();
    assert!(
        (measured - 1.0).abs() < 0.02,
        "cube volume {measured}, detail: {detail}"
    );
    let _ = std::fs::remove_dir_all(&out);
}

#[test]
fn missing_external_tool_is_skipped_not_fatal() {
    let out = temp_dir("missing-tool");
    let (code, detail) = run_bench(&out, "cube", "tetgen");
    // Whether tetgen is installed or not, the command itself succeeds.
    assert_eq!(code, 0, "{detail}");
    let json = std::fs::read_to_string(out.join("bench-report.json")).unwrap();
    let value: serde_json::Value = serde_json::from_str(&json).unwrap();
    let status = value["runs"][0]["status"].as_str().unwrap().to_string();
    assert!(
        status == "ok" || status == "skipped",
        "unexpected status {status}: {detail}"
    );
    let _ = std::fs::remove_dir_all(&out);
}

/// A gmsh smoke test that skips gracefully when the executable is absent.
#[test]
fn gmsh_plate_is_meshed_when_available() {
    let gmsh = xtask::bench::tools::all()
        .into_iter()
        .find(|adapter| adapter.id() == "gmsh")
        .expect("the gmsh adapter is registered");
    if gmsh.discover().is_none() {
        eprintln!("gmsh not found; skipping the gmsh smoke test");
        return;
    }
    let out = temp_dir("gmsh-plate");
    let (code, detail) = run_bench(&out, "plate_with_hole", "gmsh");
    assert_eq!(code, 0, "{detail}");
    let json = std::fs::read_to_string(out.join("bench-report.json")).unwrap();
    let value: serde_json::Value = serde_json::from_str(&json).unwrap();
    let run = &value["runs"][0];
    assert_eq!(run["status"], "ok", "{detail}");
    assert!(run["metrics"]["elements"].as_u64().unwrap() > 0);
    let _ = std::fs::remove_dir_all(&out);
}
