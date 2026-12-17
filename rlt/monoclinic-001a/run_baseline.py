#!/usr/bin/env python3
"""RLT-MONOCLINIC-001A baseline acceptance harness (standard library only).

Clones the pinned upstream commit into an isolated work directory, verifies the
upstream SHA-256 manifest before anything else runs, then executes the upstream
checks unmodified. Upstream acceptance criteria (process exit codes) decide
PASS/FAIL. Transcript comparison is reported separately and never changes a
status. A PASS means that a program exited successfully. It proves no theorem.

Exit codes
  0  every required check PASS
  1  at least one check FAIL
  2  harness usage or internal error
  3  no FAIL, but at least one check is UNSUPPORTED, TIMEOUT, BLOCKED or NOT_RUN
"""
import argparse, concurrent.futures as cf, csv, datetime as dt, hashlib, json, os
import platform, re, shutil, signal, subprocess as sp, sys, time
from pathlib import Path

PIN = "ad1b2a08ae97b99386fe137b9d7bff0e97853fe7"
HERE = Path(__file__).resolve().parent
STATUSES = ("PASS", "FAIL", "UNSUPPORTED", "TIMEOUT", "BLOCKED", "NOT_RUN")
PHASES = ("environment", "manifest", "review", "replay", "make-replay")
CXX_GROUPS = {"H", "U"}          # these groups compile C++17 sources with g++
MIN_DISK_GB, MIN_MEM_GB = 2.0, 2.0
# Only elapsed-time fields are normalised before transcripts are compared.
TIMING = re.compile(r"((?:seconds|elapsed(?:_seconds)?)['\"]?[:=]?\s+)\d+(?:\.\d+)?(?:e-?\d+)?")


def sha(data):
    return hashlib.sha256(data if isinstance(data, bytes) else Path(data).read_bytes()).hexdigest()


def normalise(text):
    return TIMING.sub(r"\1<T>", text)


def now():
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


def out_of(cmd, cwd=None):
    try:
        r = sp.run(cmd, cwd=cwd, stdout=sp.PIPE, stderr=sp.STDOUT, text=True, timeout=120)
        return r.stdout.strip()
    except (OSError, sp.TimeoutExpired) as e:
        return f"unavailable: {e}"


class Run:
    def __init__(self, checkout, python, results, scratch):
        self.checkout, self.python = Path(checkout), str(python)
        self.results, self.scratch = Path(results), Path(scratch)
        self.logs = self.results / "logs"
        self.logs.mkdir(parents=True, exist_ok=True)
        self.scratch.mkdir(parents=True, exist_ok=True)

    def env(self, tag):
        tmp = self.scratch / ("tmp-" + tag)
        tmp.mkdir(parents=True, exist_ok=True)
        env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}
        # The first two are the Makefile's own exports.
        env.update(PYTHONDONTWRITEBYTECODE="1", OPENBLAS_NUM_THREADS="1", TMPDIR=str(tmp))
        return env

    def execute(self, ident, cmd, timeout, kind):
        """Run one command. Kill its whole process group at the timeout."""
        log = self.logs / (re.sub(r"[^\w.-]+", "_", ident) + ".txt")
        started, t = now(), time.monotonic()
        timed_out = False
        with log.open("wb") as f:
            p = sp.Popen(cmd, cwd=self.checkout, stdout=f, stderr=sp.STDOUT,
                         stdin=sp.DEVNULL, env=self.env(log.stem), start_new_session=True)
            while True:
                pid, st, ru = os.wait4(p.pid, os.WNOHANG)
                if pid:
                    break
                if time.monotonic() - t > timeout:
                    timed_out = True
                    os.killpg(p.pid, signal.SIGKILL)
                    _, st, ru = os.wait4(p.pid, 0)
                    break
                time.sleep(0.05)
            p.returncode = os.waitstatus_to_exitcode(st)
        shown = [c.replace(self.python, "$PYTHON") for c in map(str, cmd)]
        return dict(id=ident, kind=kind,
                    status="TIMEOUT" if timed_out else "PASS" if p.returncode == 0 else "FAIL",
                    command=" ".join(shown), exit_code=p.returncode, started_utc=started,
                    wall_s=round(time.monotonic() - t, 2), timeout_s=timeout,
                    cpu_user_s=round(ru.ru_utime, 2), cpu_sys_s=round(ru.ru_stime, 2),
                    max_rss_mb=round(ru.ru_maxrss / 1024, 1),
                    log=str(log.relative_to(self.results)), log_sha256=sha(log))


def skipped(ident, kind, status, reason):
    return dict(id=ident, kind=kind, status=status, reason=reason)


def tsv(path):
    with Path(path).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def upstream_groups(checkout):
    """The 24 groups with their upstream-reported command counts and digests."""
    return {r["run"]: r for r in tsv(checkout / "docs/registers/replay_runs.tsv")}


def compare(checkout, group, text):
    ref = (checkout / "docs/replays" / f"{group}.txt").read_text(encoding="utf-8")
    a, b = normalise(ref).splitlines(), normalise(text).splitlines()
    res = dict(normalised_sha256=sha("\n".join(b).encode()),
               upstream_normalised_sha256=sha("\n".join(a).encode()),
               transcript="IDENTICAL_EXCEPT_TIMINGS" if a == b else
               "SAME_LINES_REORDERED" if sorted(a) == sorted(b) else "DIFFERS")
    if a != b:
        diff = [dict(line=i + 1, upstream=x[:300], reproduced=y[:300])
                for i, (x, y) in enumerate(zip(a, b)) if x != y]
        res.update(upstream_lines=len(a), reproduced_lines=len(b),
                   differing_lines=len(diff), first_differences=diff[:3])
    return res


def compare_review(run, script, rec):
    """Byte comparison with the upstream record of the same review command."""
    stem = Path(script).stem
    log = (run.results / rec["log"]).read_text(encoding="utf-8", errors="replace")
    if script.startswith("research/"):
        name = "research/checks.txt"          # one record holds both research checks
    else:
        name = f"docs/checks/{ {'inspect_pdf': 'pdf'}.get(stem, stem.removeprefix('check_')) }.txt"
    ref = run.checkout / name
    if ref.is_file():
        text = ref.read_text(encoding="utf-8")
        same = bool(log) and (log in text if script.startswith("research/") else log == text)
        rec.update(upstream_record=name, transcript="IDENTICAL" if same else "DIFFERS")
    return rec


def judge_group(run, group, rec, subdir):
    """Attach the transcript evidence for one group and tighten PASS."""
    src = run.checkout / "verification/replays" / f"{group}.txt"
    planned = int(upstream_groups(run.checkout)[group]["successful exits"])
    if not src.is_file():
        rec.setdefault("reason", "no transcript was written")
        if rec["status"] == "PASS":
            rec["status"] = "FAIL"
        return rec
    dest = run.results / subdir / f"{group}.txt"
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(src, dest)
    text = dest.read_text(encoding="utf-8", errors="replace")
    exits = [(int(a), float(b)) for a, b in re.findall(r"^Exit (-?\d+) seconds ([\d.]+)$", text, re.M)]
    rec.update(transcript_file=str(dest.relative_to(run.results)), transcript_sha256=sha(dest),
               commands_planned=planned, command_exits=[e for e, _ in exits],
               command_seconds=[s for _, s in exits])
    if rec["status"] == "PASS" and [e for e, _ in exits] != [0] * planned:
        rec.update(status="FAIL", reason="recorded exits differ from the planned command count")
    rec.update(compare(run.checkout, group, text))
    return rec


def run_group(run, group, timeout):
    old = run.checkout / "verification/replays" / f"{group}.txt"
    old.unlink(missing_ok=True)
    rec = run.execute(f"replay:{group}", [run.python, "scripts/replay.py", group], timeout,
                      "computational")
    return judge_group(run, group, rec, "replays")


def run_manifest(run, ident="manifest:before"):
    rec = run.execute(ident, [run.python, "scripts/manifest.py"], 300, "integrity")
    listed = len((run.checkout / "SHA256SUMS").read_text().splitlines())
    rec["files_listed"] = listed
    return rec


def register_rows(run, checks):
    """Project group transcripts onto the rows of docs/registers/replays.tsv."""
    by_id, seen, rows = {c["id"]: c for c in checks}, {}, []
    for r in tsv(run.checkout / "docs/registers/replays.tsv"):
        g = r["replay group"]
        cmd, rec = r["command after python -Bu"], by_id.get(f"replay:{g}")
        status = "NOT_RUN"
        if rec and "transcript_file" in rec:
            if g in ("check", "lines", "supplement"):
                text = (run.results / rec["transcript_file"]).read_text()
                name = f"{r['directory']}/{cmd.split()[0].removesuffix('.py')}"
                # Upstream prints either "dir/name" or "dir name.py".
                hit = [re.sub(r"\.py$", "", x.replace(" ", "/")) for x in
                       re.findall(r"^PASS (.+)$", text, re.M)]
                ran = [re.sub(r"\.py$", "", x.replace(" ", "/")) for x in
                       re.findall(r"^RUN (.+)$", text, re.M)]
                status = "PASS" if name in hit else rec["status"] if name in ran else "NOT_RUN"
            else:
                n = seen[g] = seen.get(g, -1) + 1
                ex = rec["command_exits"]
                status = ("PASS" if ex[n] == 0 else "FAIL") if n < len(ex) else \
                    rec["status"] if n == len(ex) and rec["status"] != "PASS" else "NOT_RUN"
        elif rec:
            status = rec["status"]
        rows.append(dict(group=g, driver=r["exact driver"], command=cmd, consumer=r["mathematical consumer"],
                         arithmetic=r["arithmetic"], checked_scope=r["checked scope"],
                         upstream_reported=r["status"], reproduced=status))
    return rows


def preflight(work, python):
    info = dict(platform=platform.platform(), machine=platform.machine(), cpus=os.cpu_count(),
                disk_free_gb=round(shutil.disk_usage(work).free / 1e9, 1),
                harness_python=platform.python_version(),
                python=out_of([python, "-c", "import sys; print(sys.version.split()[0])"]),
                make=out_of(["make", "--version"]).splitlines()[0],
                gxx=out_of(["g++", "--version"]).splitlines()[0],
                git=out_of(["git", "--version"]))
    try:
        cpu = re.search(r"model name\s*:\s*(.+)", Path("/proc/cpuinfo").read_text())
        info["cpu_model"] = cpu.group(1) if cpu else None
        mem = dict(re.findall(r"^(\w+):\s+(\d+)", Path("/proc/meminfo").read_text(), re.M))
        info["mem_total_gb"] = round(int(mem["MemTotal"]) / 1e6, 1)
        info["mem_available_gb"] = round(int(mem["MemAvailable"]) / 1e6, 1)
    except OSError:
        pass
    return info


def environment_check(info, has_make):
    rec = dict(id="environment", kind="environment", status="PASS")
    if not re.match(r"3\.12\.", info["python"]):
        rec.update(status="UNSUPPORTED", reason=f"Python 3.12 required, found {info['python']}")
    elif not has_make:
        rec.update(status="UNSUPPORTED", reason="GNU Make not found")
    elif info["disk_free_gb"] < MIN_DISK_GB or info.get("mem_available_gb", 99) < MIN_MEM_GB:
        rec.update(status="BLOCKED", reason="insufficient free disk or memory")
    return rec


def make_venv(work, python):
    venv = work / "venv"
    py = venv / "bin/python"
    if not py.exists():
        sp.run([python, "-m", "venv", str(venv)], check=True)
    r = sp.run([str(py), "-m", "pip", "install", "--disable-pip-version-check", "-q", "-r",
                str(work / "checkout/requirements.txt")])
    return py, r.returncode


def finish(args, meta, checks, rows, results):
    counts = {s: sum(c["status"] == s for c in checks) for s in STATUSES}
    code = 1 if counts["FAIL"] else 0 if counts["PASS"] == len(checks) else 3
    disc = [dict(id=c["id"], type="status", detail=c["status"], reason=c.get("reason"))
            for c in checks if c["status"] != "PASS"]
    disc += [dict(id=c["id"], type="transcript", detail=c["transcript"],
                  differing_lines=c.get("differing_lines"), first_differences=c.get("first_differences"))
             for c in checks if not c.get("transcript", "IDENTICAL").startswith("IDENTICAL")]
    disc += meta.pop("extra_discrepancies", [])
    meta.update(finished_utc=now(), acceptance_exit_code=code)
    doc = dict(schema="rlt-monoclinic-001a/1", meta=meta, summary=counts, checks=checks,
               register_rows=rows, discrepancies=disc,
               scope="Exit status of finite programs at the pinned commit. No theorem, classification "
                     "result or physical observation is established by these records.")
    (results / "results.json").write_text(json.dumps(doc, indent=1, ensure_ascii=False) + "\n")
    cols = ["id", "kind", "status", "exit_code", "wall_s", "cpu_user_s", "max_rss_mb", "transcript", "log_sha256",
            "transcript_sha256"]
    with (results / "results.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(checks)
    if rows:
        with (results / "register_rows.tsv").open("w", newline="") as f:
            w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    print(json.dumps(counts), "discrepancies:", len(disc), "exit", code)
    return code


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--repo", default=str(HERE.parents[1]),
                    help="git URL or path that contains the pinned commit (default: this fork)")
    ap.add_argument("--work", required=True, help="new or reusable directory outside the repository")
    ap.add_argument("--results", help="evidence directory (default: WORK/results)")
    ap.add_argument("--python", default="python3.12", help="Python 3.12 used to create the venv")
    ap.add_argument("--phases", default=",".join(PHASES))
    ap.add_argument("--groups", help="comma-separated subset of the 24 replay groups")
    ap.add_argument("--jobs", type=int, default=2, help="concurrent replay groups")
    ap.add_argument("--timeout", type=float, default=1800, help="seconds per check")
    a = ap.parse_args()
    phases = a.phases.split(",")
    if set(phases) - set(PHASES) or a.jobs < 1:
        ap.error(f"phases must come from {PHASES} and jobs must be positive")
    if not __debug__:
        ap.error("run with assertions enabled")
    work = Path(a.work).resolve()
    if work.is_relative_to(HERE.parents[1]):
        ap.error("--work must lie outside the repository")
    work.mkdir(parents=True, exist_ok=True)
    results = Path(a.results).resolve() if a.results else work / "results"
    if results.exists() and any(results.iterdir()):
        ap.error(f"{results} is not empty, choose a fresh evidence directory")
    results.mkdir(parents=True, exist_ok=True)
    checkout = work / "checkout"
    if checkout.exists():
        ap.error(f"{checkout} exists, use a fresh --work (a reused checkout is not a clean baseline)")
    url = Path(a.repo).resolve().as_uri() if Path(a.repo).exists() else a.repo
    def git(*c):
        sp.run(["git", *c], check=True)
    git("init", "-q", str(checkout))
    git("-C", str(checkout), "fetch", "-q", "--depth", "1", url, PIN)
    git("-C", str(checkout), "-c", "advice.detachedHead=false", "checkout", "-q", "--detach", "FETCH_HEAD")
    head = out_of(["git", "rev-parse", "HEAD"], checkout)
    if head != PIN:
        sys.exit(f"checkout is at {head}, expected {PIN}")

    info = preflight(work, a.python)
    meta = dict(assignment="RLT-MONOCLINIC-001A", pinned_commit=PIN,
                tree=out_of(["git", "rev-parse", "HEAD^{tree}"], checkout),
                harness_sha256=sha(Path(__file__)), started_utc=now(), host=info,
                parameters=dict(phases=phases, groups=a.groups, jobs=a.jobs, timeout_s=a.timeout),
                upstream_manifest_sha256=sha(checkout / "SHA256SUMS"),
                requirements_sha256=sha(checkout / "requirements.txt"))
    checks, rows = [], []
    all_groups = list(upstream_groups(checkout))
    if len(all_groups) != 24:
        sys.exit(f"expected 24 replay groups, register lists {len(all_groups)}")
    chosen = a.groups.split(",") if a.groups else all_groups
    if set(chosen) - set(all_groups):
        ap.error("unknown replay group")

    envrec = environment_check(info, shutil.which("make"))
    checks.append(envrec)
    ok = envrec["status"] == "PASS"
    run = Run(checkout, a.python, results, work / "scratch")
    # The manifest script needs only the standard library, so it precedes pip.
    if ok:
        man = run_manifest(run)
        ok = man["status"] == "PASS"
    else:
        man = skipped("manifest:before", "integrity", "BLOCKED", "environment check did not pass")
    checks.append(man)
    reason = "an earlier prerequisite did not pass"
    if ok and {"review", "replay", "make-replay"} & set(phases):
        py, code = make_venv(work, a.python)
        freeze = out_of([str(py), "-m", "pip", "freeze"])
        (results / "pip-freeze.txt").write_text(freeze + "\n")
        dep = dict(id="dependencies", kind="environment", status="PASS" if code == 0 else "BLOCKED",
                   command="$PYTHON -m pip install -r requirements.txt", exit_code=code)
        checks.append(dep)
        ok = code == 0
        reason = "dependency installation failed"
        run.python = str(py)

    # make review, verbatim, then each of its commands on its own.
    steps = re.findall(r"^\S+ (\S+\.py)$", out_of(["make", "-n", "review"], checkout), re.M)
    if "review" in phases and ok:
        checks.append(run.execute("review:make", ["make", "review", f"PYTHON={run.python}"], a.timeout, "computational"))
        for s in steps:
            checks.append(compare_review(run, s, run.execute(
                f"review:{s}", [run.python, s], a.timeout, "computational")))
    else:
        st, why = ("BLOCKED", reason) if not ok else ("NOT_RUN", "phase not selected")
        checks += [skipped("review:" + s, "computational", st, why) for s in ["make", *steps]]

    if "replay" in phases and ok:
        def one(g):
            if g not in chosen:
                return skipped(f"replay:{g}", "computational", "NOT_RUN", "group not selected")
            if g in CXX_GROUPS and not shutil.which("g++"):
                return skipped(f"replay:{g}", "computational", "BLOCKED", "g++ not found")
            r = run_group(run, g, a.timeout)
            print(g, r["status"], r["wall_s"], r.get("transcript"), flush=True)
            return r
        with cf.ThreadPoolExecutor(a.jobs) as pool:
            checks += list(pool.map(one, all_groups))
    else:
        st, why = ("BLOCKED", reason) if not ok else ("NOT_RUN", "phase not selected")
        checks += [skipped(f"replay:{g}", "computational", st, why) for g in all_groups]
    rows = register_rows(run, checks)

    if "make-replay" in phases and ok:
        shutil.rmtree(checkout / "verification/replays", ignore_errors=True)
        rec = run.execute("replay:make", ["make", "replay", f"PYTHON={run.python}"], 4 * a.timeout, "computational")
        rec["groups"] = {}
        for g in all_groups:
            sub = judge_group(run, g, dict(id=g, status=rec["status"]), "make-replay")
            first = next(c for c in checks if c["id"] == f"replay:{g}")
            rec["groups"][g] = dict(command_exits=sub.get("command_exits"), transcript=sub.get("transcript"),
                                    transcript_sha256=sub.get("transcript_sha256"),
                                    matches_first_run=sub.get("normalised_sha256") == first.get("normalised_sha256")
                                    if "normalised_sha256" in first else None)
            if rec["status"] == "PASS" and sub["status"] != "PASS":
                rec.update(status="FAIL", reason=f"group {g}: {sub.get('reason')}")
        checks.append(rec)
    else:
        st, why = ("BLOCKED", reason) if not ok else ("NOT_RUN", "phase not selected")
        checks.append(skipped("replay:make", "computational", st, why))

    if man["status"] == "PASS":
        checks.append(run_manifest(run, "manifest:after"))
    changed = out_of(["git", "status", "--porcelain"], checkout)
    meta["checkout_changes_after_run"] = changed.splitlines()
    mism = [g for g, r in upstream_groups(checkout).items() if sha(checkout / r["transcript"]) != r["sha256"]]
    meta["upstream_transcripts_not_matching_register"] = mism
    shutil.rmtree(work / "scratch", ignore_errors=True)
    return finish(a, meta, checks, rows, results)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (sp.CalledProcessError, OSError, AssertionError, StopIteration) as e:
        print("harness error:", repr(e), file=sys.stderr)
        sys.exit(2)
