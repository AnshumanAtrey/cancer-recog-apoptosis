#!/usr/bin/env python3
"""
runlog — capture script output to a timestamped, commit-stamped log file.

Purpose: make every Colab run reproducible and shareable. Instead of copy-pasting
cell output by hand, each run is teed to BOTH the cell display and a file:

    runs/logs/<step>_<UTC-timestamp>_<gitSHA>.log

The git commit SHA is in the filename AND the header, so the output is intrinsically
linked to the exact code version that produced it — regardless of which commit later
stores the log. Download it from Colab and share it; commit it to runs/logs/.

Usage (in a Colab notebook, after the repo is cloned):

    import sys
    from scripts.runlog import new_log, run_logged, finalize
    RUNLOG = new_log("step2")                              # one log per session
    run_logged([sys.executable, "-u", "scripts/03_census_fetch.py", "explore"], RUNLOG)
    run_logged([sys.executable, "-u", "scripts/03_census_fetch.py", "fetch"],   RUNLOG)
    finalize(RUNLOG)                                       # prints path + downloads
"""

from __future__ import annotations

import datetime
import platform
import subprocess
import sys
import threading
from pathlib import Path


def _git(repo_dir: Path, *args: str) -> str:
    try:
        return subprocess.check_output(["git", "-C", str(repo_dir), *args],
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return ""


def _echo(text: str) -> None:
    """Write to stdout WITHOUT ever dying on the console's encoding.

    The log file is UTF-8, but the console is not: on Windows sys.stdout defaults to cp1252,
    so a single non-latin-1 character (an arrow in a banner, a Greek letter in a tool's
    traceback) raised UnicodeEncodeError and killed the whole run_logged call — losing the
    log at precisely the moment something was going wrong. Degrade the console copy; never
    let it take the run down.
    """
    try:
        sys.stdout.write(text)
    except UnicodeEncodeError:
        enc = sys.stdout.encoding or "ascii"
        sys.stdout.write(text.encode(enc, "replace").decode(enc, "replace"))
    sys.stdout.flush()


def _utc_stamp() -> str:
    # timezone-aware UTC (utcnow() is deprecated in 3.12+)
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def new_log(step: str, repo_dir: str | Path = ".", logs_dir: str | Path | None = None) -> Path:
    """Create a fresh run-log file with a header. Returns its Path."""
    repo_dir = Path(repo_dir).resolve()
    short = _git(repo_dir, "rev-parse", "--short", "HEAD") or "nogit"
    full = _git(repo_dir, "rev-parse", "HEAD") or "nogit"
    branch = _git(repo_dir, "rev-parse", "--abbrev-ref", "HEAD") or "?"
    dirty = bool(_git(repo_dir, "status", "--porcelain"))
    ts = _utc_stamp()

    logs = Path(logs_dir) if logs_dir else repo_dir / "runs" / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    path = logs / f"{step}_{ts}_{short}.log"

    header = [
        "# cancer-recog-apoptosis — run log",
        f"# step          : {step}",
        f"# utc           : {ts}",
        f"# commit_short  : {short}{'  (+uncommitted changes)' if dirty else ''}",
        f"# commit_full   : {full}",
        f"# branch        : {branch}",
        f"# python        : {platform.python_version()}",
        f"# platform      : {platform.platform()}",
        "#" + "=" * 64,
        "",
    ]
    # encoding is EXPLICIT: Windows defaults to cp1252, which mangles the em-dash in the
    # header and raises UnicodeEncodeError on any non-latin-1 byte a subprocess emits.
    path.write_text("\n".join(header), encoding="utf-8")
    print(f"[runlog] writing -> {path}  (commit {short}{'+dirty' if dirty else ''})")
    return path


def tee_prints(log_path: str | Path) -> "callable":
    """Make every subsequent print() ALSO land in log_path. Returns an undo callable.

    WHY THIS EXISTS: new_log() only writes the header; run_logged() does the teeing, but it
    tees a SUBPROCESS. A notebook that does its work INLINE in the cell (no subprocess) gets
    a header and nothing else -- which is exactly how RUNG-30c shipped a 377-byte log while
    the real output went only to the Colab cell. Call this right after new_log() in any
    in-process run.

    Patches builtins.print, so the daemon heartbeat thread is captured too (rule 7 wants the
    heartbeat visible in the record, not just on screen). Appends under a lock because the
    heartbeat thread and the main loop both print. Never raises: a logging failure must not
    kill a GPU run that has already burned an hour.
    """
    import builtins

    log_path = Path(log_path)
    real_print = builtins.print
    lock = threading.Lock()

    def tee_print(*args, **kwargs):
        # Render once, then write to both sinks. The console half MUST go through _echo:
        # a raw print() of a non-latin-1 char (checkmark, em-dash, a unicode traceback)
        # raises UnicodeEncodeError on Windows cp1252 and would kill the run before the
        # log write is even reached -- the selftest caught exactly that.
        sep = kwargs.get("sep", " ")
        end = kwargs.get("end", "\n")
        text = sep.join(str(a) for a in args) + end
        _echo(text)
        try:
            with lock:
                # errors="replace": a unicode traceback must never abort the run
                with open(log_path, "a", encoding="utf-8", errors="replace") as fh:
                    fh.write(text)
        except Exception:
            pass

    builtins.print = tee_print

    def undo():
        builtins.print = real_print

    return undo


def run_logged(cmd: list[str], log_path: str | Path, label: str | None = None) -> int:
    """Run `cmd`, tee each line to stdout AND append to `log_path`. Returns exit code."""
    log_path = Path(log_path)
    with open(log_path, "a", encoding="utf-8", errors="replace") as f:
        banner = f"\n$ {label or ' '.join(cmd)}\n"
        _echo(banner); f.write(banner); f.flush()
        try:
            # encoding/errors are EXPLICIT: without them Python decodes the child's output
            # with the OS default (cp1252 on Windows) and dies on the first UTF-8 byte —
            # losing the whole run log at the moment a tool prints a unicode traceback.
            proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                    text=True, bufsize=1,
                                    encoding="utf-8", errors="replace")
        except FileNotFoundError as e:
            msg = f"[runlog] command not found: {e}\n"
            _echo(msg); f.write(msg)
            return 127
        for line in proc.stdout:
            _echo(line)
            f.write(line); f.flush()
        rc = proc.wait()
        tail = f"[exit {rc}]\n"
        _echo(tail); f.write(tail); f.flush()
    return rc


def finalize(log_path: str | Path, download: bool = True) -> Path:
    """Print the log path and (in Colab) trigger a browser download."""
    log_path = Path(log_path)
    size = log_path.stat().st_size if log_path.exists() else 0
    print(f"\n[runlog] complete -> {log_path}  ({size} bytes)")
    print(f"[runlog] share this file; commit it to runs/logs/ to link output <-> commit")
    if download:
        try:
            from google.colab import files  # type: ignore
            files.download(str(log_path))
        except ImportError:
            print("[runlog] (not in Colab - download skipped)")
        except Exception as e:
            print(f"[runlog] (download skipped: {type(e).__name__}: {e})")
    return log_path


if __name__ == "__main__":
    # tiny self-test: log an echo and finalize without download
    p = new_log("selftest")
    run_logged([sys.executable, "-c", "print('hello from runlog')"], p)
    finalize(p, download=False)
