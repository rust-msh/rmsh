//! `cargo xtask` — repository automation for rmsh.
//!
//! Currently the only command is `bench`, the mesh benchmark harness (see
//! [`bench`]). The CLI is hand-rolled (no clap), mirroring `crates/cli`: a
//! thin `main.rs` wrapper, a testable [`run`] seam that takes argv and
//! writers, typed commands and stable exit codes.

pub mod bench;

use std::io::{self, Write};
use std::path::{Path, PathBuf};

/// Successful run.
pub const EXIT_OK: i32 = 0;
/// A baseline gate reported a regression.
pub const EXIT_REGRESSION: i32 = 1;
/// Bad command line.
pub const EXIT_USAGE: i32 = 2;
/// A runtime failure (I/O, report writing, ...).
pub const EXIT_RUNTIME: i32 = 3;

/// The top-level help text.
pub const HELP: &str = "\
rmsh xtask

USAGE:
    cargo xtask <COMMAND>

COMMANDS:
    bench     Run the mesh benchmark harness
    help      Show this help

Run `cargo xtask bench --help` for benchmark options.
";

/// The `bench` help text.
pub const BENCH_HELP: &str = "\
USAGE:
    cargo xtask bench [OPTIONS]

OPTIONS:
    --case <ID>          Run only this case (repeatable; default all)
    --tool <ID>          Run only this implementation (repeatable; default all)
                         `rmsh` selects every rmsh-* implementation
    --size <LEN>         Override every case's target element size (scaling run)
    --reps <N>           Timing repetitions (default 3)
    --out <DIR>          Report directory (default target/bench)
    --format <LIST>      Comma-separated: json,csv,md (default all)
    --baseline <PATH>    Baseline path (default benchmarks/baseline.json)
    --update-baseline    Write the baseline from this run
    --gate               Compare against the baseline and exit 1 on regression
    --time-tol <R>       Allowed time regression ratio for --gate (default 1.25)
    --quality-tol <R>    Allowed p95 radius-edge regression ratio (default 1.10)
    --quality-only       With --gate, ignore time and gate quality only
    --strict             With --gate, fail on runs missing from the baseline
    --list               List cases and discovered tools, then exit
    --timeout <SECS>     External tool timeout (default 300)
    --keep               Keep per-run work directories
    --verbose            Print per-run progress
    -h, --help           Show this help

Run with `--release` for meaningful timings:
    cargo xtask-release bench
    (or: cargo run --release --package xtask -- bench)
";

/// Which report files `bench` writes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    Json,
    Csv,
    Markdown,
}

impl Format {
    /// The file name (without directory) for this format.
    pub fn file_name(self) -> &'static str {
        match self {
            Format::Json => "bench-report.json",
            Format::Csv => "bench-report.csv",
            Format::Markdown => "bench-report.md",
        }
    }
}

/// Parsed command line.
#[derive(Debug)]
pub enum Command {
    Bench(BenchArgs),
    Help,
    BenchHelp,
}

/// `bench` options.
#[derive(Debug, Clone)]
pub struct BenchArgs {
    pub cases: Vec<String>,
    pub tools: Vec<String>,
    /// Overrides every case's target element size (scaling runs).
    pub size: Option<f64>,
    pub reps: usize,
    pub out_dir: PathBuf,
    pub formats: Vec<Format>,
    pub baseline: PathBuf,
    pub update_baseline: bool,
    pub gate: bool,
    pub time_tol: f64,
    pub quality_tol: f64,
    /// With `--gate`, ignore time regressions and gate quality only. CI runs
    /// against a baseline produced on a different machine, so only quality is
    /// comparable.
    pub quality_only: bool,
    pub strict: bool,
    pub list: bool,
    pub timeout_secs: u64,
    pub keep: bool,
    pub verbose: bool,
}

impl Default for BenchArgs {
    fn default() -> Self {
        BenchArgs {
            cases: Vec::new(),
            tools: Vec::new(),
            size: None,
            reps: 3,
            out_dir: repo_root().join("target").join("bench"),
            formats: vec![Format::Json, Format::Csv, Format::Markdown],
            baseline: repo_root().join("benchmarks").join("baseline.json"),
            update_baseline: false,
            gate: false,
            time_tol: 1.25,
            quality_tol: 1.10,
            quality_only: false,
            strict: false,
            list: false,
            timeout_secs: 300,
            keep: false,
            verbose: false,
        }
    }
}

/// The repository root (the parent of this `xtask` crate).
pub fn repo_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .expect("xtask lives directly under the repository root")
        .to_path_buf()
}

/// Run from `std::env::args()`, writing to the process stdio.
pub fn run_from_env() -> i32 {
    let argv: Vec<String> = std::env::args().collect();
    let mut out = io::stdout();
    let mut err = io::stderr();
    run(&argv, &mut out, &mut err)
}

/// The testable entry point: parse `argv` and dispatch.
pub fn run(argv: &[String], out: &mut dyn Write, err: &mut dyn Write) -> i32 {
    match parse(argv) {
        Ok(Command::Help) => {
            let _ = writeln!(out, "{HELP}");
            EXIT_OK
        }
        Ok(Command::BenchHelp) => {
            let _ = writeln!(out, "{BENCH_HELP}");
            EXIT_OK
        }
        Ok(Command::Bench(args)) => bench::run(args, out, err),
        Err(message) => {
            let _ = writeln!(err, "xtask: {message}\n\n{HELP}");
            EXIT_USAGE
        }
    }
}

/// Parse `argv` (including the program name at index 0).
pub fn parse(argv: &[String]) -> Result<Command, String> {
    let mut it = argv.iter().skip(1);
    let Some(sub) = it.next() else {
        return Ok(Command::Help);
    };
    match sub.as_str() {
        "bench" => {
            let mut args = BenchArgs::default();
            let mut rest = it.peekable();
            while let Some(tok) = rest.next() {
                match tok.as_str() {
                    "-h" | "--help" => return Ok(Command::BenchHelp),
                    "--case" => args.cases.push(take(&mut rest, "--case")?),
                    "--tool" => args.tools.push(take(&mut rest, "--tool")?),
                    "--size" => args.size = Some(parse_f64(&take(&mut rest, "--size")?, "--size")?),
                    "--reps" => args.reps = parse_usize(&take(&mut rest, "--reps")?, "--reps")?,
                    "--out" => args.out_dir = PathBuf::from(take(&mut rest, "--out")?),
                    "--format" => args.formats = parse_formats(&take(&mut rest, "--format")?)?,
                    "--baseline" => args.baseline = PathBuf::from(take(&mut rest, "--baseline")?),
                    "--update-baseline" => args.update_baseline = true,
                    "--gate" => args.gate = true,
                    "--time-tol" => {
                        args.time_tol = parse_f64(&take(&mut rest, "--time-tol")?, "--time-tol")?
                    }
                    "--quality-tol" => {
                        args.quality_tol =
                            parse_f64(&take(&mut rest, "--quality-tol")?, "--quality-tol")?
                    }
                    "--quality-only" => args.quality_only = true,
                    "--strict" => args.strict = true,
                    "--list" => args.list = true,
                    "--timeout" => {
                        args.timeout_secs = parse_u64(&take(&mut rest, "--timeout")?, "--timeout")?
                    }
                    "--keep" => args.keep = true,
                    "--verbose" => args.verbose = true,
                    other => return Err(format!("unknown bench option {other:?}")),
                }
            }
            Ok(Command::Bench(args))
        }
        "help" | "-h" | "--help" => Ok(Command::Help),
        other => Err(format!("unknown command {other:?}")),
    }
}

fn take<I>(it: &mut I, name: &str) -> Result<String, String>
where
    I: Iterator,
    I::Item: AsRef<str>,
{
    it.next()
        .map(|value| value.as_ref().to_string())
        .ok_or_else(|| format!("{name} requires a value"))
}

fn parse_usize(s: &str, name: &str) -> Result<usize, String> {
    s.parse()
        .map_err(|_| format!("{name} expects a positive integer, got {s:?}"))
}

fn parse_u64(s: &str, name: &str) -> Result<u64, String> {
    s.parse()
        .map_err(|_| format!("{name} expects an integer, got {s:?}"))
}

fn parse_f64(s: &str, name: &str) -> Result<f64, String> {
    s.parse()
        .map_err(|_| format!("{name} expects a number, got {s:?}"))
}

fn parse_formats(s: &str) -> Result<Vec<Format>, String> {
    let mut out = Vec::new();
    for part in s.split(',') {
        let format = match part.trim() {
            "json" => Format::Json,
            "csv" => Format::Csv,
            "md" | "markdown" => Format::Markdown,
            other => return Err(format!("unknown format {other:?} (expected json, csv, md)")),
        };
        if !out.contains(&format) {
            out.push(format);
        }
    }
    if out.is_empty() {
        return Err("empty --format list".to_string());
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn argv(words: &[&str]) -> Vec<String> {
        words.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn bare_invocation_is_help() {
        assert!(matches!(parse(&argv(&["xtask"])).unwrap(), Command::Help));
        assert!(matches!(
            parse(&argv(&["xtask", "help"])).unwrap(),
            Command::Help
        ));
    }

    #[test]
    fn unknown_command_is_an_error() {
        assert!(parse(&argv(&["xtask", "nope"])).is_err());
    }

    #[test]
    fn bench_defaults_and_overrides() {
        let Command::Bench(args) = parse(&argv(&[
            "xtask",
            "bench",
            "--case",
            "cube",
            "--tool",
            "rmsh",
            "--size",
            "0.2",
            "--reps",
            "5",
            "--format",
            "json,md",
            "--gate",
            "--quality-only",
        ]))
        .unwrap() else {
            panic!("expected bench");
        };
        assert_eq!(args.cases, vec!["cube"]);
        assert_eq!(args.tools, vec!["rmsh"]);
        assert_eq!(args.size, Some(0.2));
        assert_eq!(args.reps, 5);
        assert_eq!(args.formats, vec![Format::Json, Format::Markdown]);
        assert!(args.gate);
        assert!(args.quality_only);
        assert_eq!(args.time_tol, 1.25);
    }

    #[test]
    fn missing_option_value_is_an_error() {
        assert!(parse(&argv(&["xtask", "bench", "--case"])).is_err());
    }

    #[test]
    fn run_help_writes_and_returns_ok() {
        let mut out = Vec::new();
        let mut err = Vec::new();
        let code = run(&argv(&["xtask"]), &mut out, &mut err);
        assert_eq!(code, EXIT_OK);
        assert!(!out.is_empty());
        assert!(err.is_empty());
    }

    #[test]
    fn run_bad_usage_returns_usage_code() {
        let mut out = Vec::new();
        let mut err = Vec::new();
        let code = run(&argv(&["xtask", "nope"]), &mut out, &mut err);
        assert_eq!(code, EXIT_USAGE);
        assert!(!err.is_empty());
    }
}
