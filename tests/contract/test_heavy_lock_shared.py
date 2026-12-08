"""Guard: every heavy-run launcher takes the heavy lock SHARED.

Motivating case: the c54 campaign's untracked launcher
`runs/20261205_c54_xigamma/one_r.sh` took `scratch/heavy.lock` exclusively
(`flock <path>`), which parked a row-19 run for 60 minutes and, later, a
queued release gate, while a long pair held the lock shared. `runs/` is
untracked, so this test cannot read that file; it guards the tracked launchers
and the launcher text in docs, so the form cannot be copied from them.

Rule: a launcher that coexists with a long run writes `flock -s <lock> ...`
(or `--shared`). The one explicit exception is the release gate
`tests/release_gate.sh`: a gate is the one exclusive holder and is queued
behind the others, never beside them.

Scope: tracked shell scripts under scripts/ and tests/, plus every tracked
text file that mentions `heavy.lock`. The scan is a function
(`exclusive_flocks`) so the falsifier tests can run it on a synthetic launcher.
"""

import re
import subprocess

import pytest

from conftest import ROOT

GATE = "tests/release_gate.sh"  # the one exclusive holder by design
# Gate-only allowlist: the gate script, and the append-only board record that
# quotes a past gate-arm launcher (a gate is the sanctioned exclusive holder).
# Found on the first run: docs/dev/board_history.md line 981 says
# the exclusive form on the lock for the c21 gate arms; it is history, not edited here.
ALLOWLIST = {GATE, "docs/dev/board_history.md"}
LONG_OPTS_WITH_ARG = {"--timeout", "--conflict-exit-code"}
INVOCATION = re.compile(r"(?:^|[\s`;&|(])flock\s+(?P<rest>[^`;&|)\n]*)")


def tracked_files():
    out = subprocess.run(["git", "ls-files", "-z"], cwd=ROOT, check=True,
                         capture_output=True).stdout.decode()
    return [p for p in out.split("\0") if p]


def read_text_or_none(rel):
    try:
        return (ROOT / rel).read_text()
    except UnicodeDecodeError:
        return None


def exclusive_flocks(text, any_lock):
    """Return (lineno, line) for each `flock` invocation taking its lock
    exclusively. Only locks naming heavy.lock count, unless any_lock is True
    (shell launchers: every lock operand, e.g. `$GATE_LOCK`, counts)."""
    bad = []
    for n, line in enumerate(text.splitlines(), 1):
        for m in INVOCATION.finditer(line):
            toks = m.group("rest").split()
            shared, lock, i = False, None, 0
            while i < len(toks):
                t = toks[i]
                if t.startswith("--"):
                    shared |= t == "--shared"
                    i += 1 + (t in LONG_OPTS_WITH_ARG)
                elif t.startswith("-") and len(t) > 1:
                    shared |= "s" in t[1:]
                    i += 1 + (t[-1] in "wE")
                else:
                    lock = t.strip("\"'")
                    break
            if lock is None:
                continue
            if (any_lock or "heavy.lock" in lock) and not shared:
                bad.append((n, line.strip()))
    return bad


def scanned():
    """{relpath: (text, any_lock)} for the launchers and docs in scope."""
    files = {}
    for rel in tracked_files():
        text = read_text_or_none(rel)
        if text is None:
            continue
        if rel.endswith(".sh") and rel.startswith(("scripts/", "tests/")):
            files[rel] = (text, True)
        elif "heavy.lock" in text:
            files[rel] = (text, False)
    return files


def test_scope_is_not_vacuous():
    files = scanned()
    mentioning = sorted(r for r, (t, _) in files.items() if "heavy.lock" in t)
    assert len(mentioning) >= 1, "no tracked file mentions heavy.lock; the scan checked nothing"
    assert "PROJECT_RULES.md" in mentioning, f"PROJECT_RULES.md lost its heavy.lock text; checked: {mentioning}"
    assert GATE in files, f"{GATE} is not in the scanned launcher set: {sorted(files)}"


def test_allowlisted_gate_really_takes_the_lock_exclusively():
    """The allowlist entry must be live: if the gate went shared, drop the exemption."""
    text, _ = scanned()[GATE]
    assert exclusive_flocks(text, any_lock=True), f"{GATE} no longer takes an exclusive flock; remove the allowlist entry"


def test_every_tracked_launcher_takes_heavy_lock_shared():
    offenders = {}
    for rel, (text, any_lock) in scanned().items():
        if rel in ALLOWLIST:
            continue
        bad = exclusive_flocks(text, any_lock)
        if bad:
            offenders[rel] = bad
    assert not offenders, f"exclusive flock on heavy.lock (use `flock -s`): {offenders}"


@pytest.mark.parametrize("line", [
    "flock scratch/heavy.lock timeout 600 bash run.sh",
    "flock -x scratch/locks/heavy.lock timeout 600 bash run.sh",
    "flock -w 3600 scratch/heavy.lock timeout 600 bash run.sh",
    "bash -c 'cd /x && flo" "ck \"$ROOT/scratch/heavy.lock\" cmd'",
    "`flo" "ck scratch/heavy.lock cmd`",
])
def test_checker_flags_exclusive_forms(tmp_path, line):
    launcher = tmp_path / "one_r.sh"
    launcher.write_text("#!/bin/bash\n" + line + "\n")
    assert len(exclusive_flocks(launcher.read_text(), any_lock=False)) == 1, line


@pytest.mark.parametrize("line", [
    "flock -s scratch/heavy.lock timeout 600 bash run.sh",
    "flock --shared scratch/heavy.lock cmd",
    "flock -s -w 3600 scratch/locks/heavy.lock cmd",
    "flock -w 3600 -s scratch/locks/heavy.lock cmd",
    "flock scratch/locks/light.lock cmd",
    "the pair holds `scratch/heavy.lock` under an exclusive `flock` of it",
])
def test_checker_accepts_shared_and_unrelated(tmp_path, line):
    launcher = tmp_path / "one_s.sh"
    launcher.write_text(line + "\n")
    assert exclusive_flocks(launcher.read_text(), any_lock=False) == [], line


def _stage_text():
    """The gate's e2e stage: from the parked echo through the record line."""
    lines = (ROOT / GATE).read_text().splitlines()
    first = next(i for i, ln in enumerate(lines) if 'e2e_full parked' in ln)
    last = next(i for i, ln in enumerate(lines) if ln.startswith("flock ") and "record e2e_full" in ln)
    return "\n".join(lines[first:last + 1])


def _wait_for(path, needle, timeout=20):
    import time
    end = time.time() + timeout
    while time.time() < end:
        if path.exists() and needle in path.read_text():
            return True
        time.sleep(0.05)
    return False


def test_gate_status_shows_parked_then_running_under_contention(tmp_path):
    """Gate stage text run verbatim (stubbed `run`, private lock): while another
    process holds the lock status.txt says parked and not running; after release
    it says running, then the rc line."""
    import os
    import shutil
    flock_bin = shutil.which("flock")
    assert flock_bin, "flock not on PATH"
    lock, status, out = tmp_path / "gate.lock", tmp_path / "status.txt", tmp_path / "out"
    out.mkdir()
    lock.write_text("")
    harness = tmp_path / "stage.sh"
    harness.write_text(
        "set -u\n"
        'record() { echo "$1 rc=$2 $(date +%T)" >> "$STATUS"; }\n'
        "run() { echo stub-e2e; }\n"
        + _stage_text() + "\n")
    holder = subprocess.Popen([flock_bin, str(lock), "sleep", "60"],
                              start_new_session=True)
    gate = None
    try:
        assert _wait_for_lock_held(lock), "holder never took the lock"
        env = dict(os.environ, STATUS=str(status), OUT=str(out), GATE_LOCK=str(lock))
        status.write_text("start\n")
        gate = subprocess.Popen(["bash", str(harness)], env=env)
        assert _wait_for(status, "e2e_full parked"), status.read_text()
        import time
        time.sleep(0.5)  # parked must persist while the holder keeps the lock
        assert gate.poll() is None, "stage finished while the lock was held elsewhere"
        assert "e2e_full running" not in status.read_text(), status.read_text()
        os.killpg(holder.pid, 9)  # flock and its sleep child both hold the lock fd
        holder.wait(timeout=10)
        assert gate.wait(timeout=20) == 0
    finally:
        for p in (holder, gate):
            if p is not None and p.poll() is None:
                p.kill()
        if holder.poll() is None:
            os.killpg(holder.pid, 9)
    words = [ln.split()[0:2] for ln in status.read_text().splitlines()]
    kinds = [" ".join(w) for w in words]
    assert kinds[1:3] == ["e2e_full parked", "e2e_full running"], kinds
    assert kinds[3].startswith("e2e_full rc="), kinds
    assert "stub-e2e" in (out / "e2e_full.log").read_text()


def _wait_for_lock_held(lock, timeout=10):
    import time
    end = time.time() + timeout
    while time.time() < end:
        r = subprocess.run(["flock", "-n", str(lock), "true"])
        if r.returncode != 0:
            return True
        time.sleep(0.05)
    return False
