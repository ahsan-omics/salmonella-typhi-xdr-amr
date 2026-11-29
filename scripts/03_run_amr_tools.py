#!/usr/bin/env python3
"""Call resistance genes, point mutations and plasmid replicons on every assembly.

Five searches per genome. The point of running more than one is that the project's actual
question is whether independent tools reproduce the consortium's published calls, so the
disagreements are the result, not a nuisance.

  AMRFinderPlus                 acquired genes AND resistance point mutations
  ABRicate vs CARD              acquired genes, curated at McMaster
  ABRicate vs ResFinder         acquired genes, curated at DTU
  ABRicate vs PlasmidFinder     plasmid replicons, bundled snapshot of the catalogue
  PlasmidFinder                 plasmid replicons, current catalogue from Bitbucket

WHAT EACH ONE CAN AND CANNOT SEE
--------------------------------
Only AMRFinderPlus finds point mutations, and only because `--organism Salmonella` is
passed. An acquired gene like `blaCTX-M-15` is foreign, so detecting it is a presence
lookup any sequence catalogue can do. `gyrA` is the opposite: every Salmonella carries it
and must, since it encodes the gyrase that fluoroquinolones attack, so the question is not
whether the gene is there but which residue sits at position 83. AMRFinderPlus stores that
as 90 organism-specific rules, and **without the flag it skips mutation screening silently
and reports acquired genes only**, which would delete the whole fluoroquinolone half of this
project without any error message.

`--mutation_all` is therefore also written out. It records every rule that was screened,
including the ones that came back wild type, which is what separates "screened, not mutated"
from "never looked at". A bare call file cannot tell those apart.

ABRicate structurally cannot detect `acrB_R717Q`, because CARD and ResFinder catalogue
acquired genes and this is a point mutation in a core gene. That is a predictable
disagreement with a known cause, and worth more than a bare concordance percentage.

ON THE TWO PLASMID SEARCHES
---------------------------
These are not independent and the repository must not imply they are: both search the
PlasmidFinder catalogue, and measured here both use blastn. PlasmidFinder's `-mp` flag
suggests a choice of KMA or BLAST, but **KMA is only used for read input**; given an
assembly the tool runs blastn regardless, and pointing `-mp` at kma makes it pass kma a
BLAST option and die. So the comparison tests database version, not search algorithm.

On the first genome tested both returned IncY on the same contig at 98.82% identity and
100% coverage, which is the expected result and a reasonable sanity check.

ENVIRONMENTS
------------
ABRicate lives in its own environment because it cannot share one with AMRFinderPlus 4.2:
it depends on blast-legacy (BLAST 2.2.26, 2011) which pins curl 7.x, while AMRFinderPlus
4.2 needs libcurl >= 8.17.

Binaries are invoked by absolute path with the environment's `bin` prepended to PATH, rather
than through `conda run`. `conda run` costs 1.3 s of startup against 0.05 s, and at five
calls per genome across 200 genomes that is about 20 minutes of doing nothing. Output was
checked byte for byte identical both ways.

CARD, A WARNING FOR SCRIPT 04
-----------------------------
CARD includes intrinsic efflux and regulatory genes, not just acquired ones. On a single
Typhi genome it returns ~30 hits including `acrB`, `acrD`, `marA` and `H-NS` at 81-89%
identity, all of which every Salmonella carries. Comparing raw CARD hit counts against
ResFinder or AMRFinderPlus would therefore compare catalogue scope, not detection. Script 04
restricts the matrix to acquired genes before anything is compared.
"""

import argparse
import collections
import concurrent.futures
import csv
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ABRICATE_DBS = ["card", "resfinder", "plasmidfinder"]
ORGANISM = "Salmonella"

# A result file counts as finished only if its header is the expected one. Checking for
# existence alone is how an interrupted run leaves a truncated file behind and every later
# step quietly reads it as real. A genome with no hits legitimately produces a header and
# nothing else, so the number of rows cannot be part of the test.
HEADERS = {
    "amrfinder": "Name",
    "abricate": "#FILE",
    "plasmidfinder": "Database",
}


# ---- environments ----------------------------------------------------------------------

def conda_prefixes():
    """Absolute paths of the two environments, resolved once."""
    conda = os.environ.get("CONDA_EXE") or shutil.which("conda")
    if not conda:
        sys.exit("conda not found on PATH; cannot locate the tool environments")
    out = subprocess.run([conda, "env", "list", "--json"],
                         capture_output=True, text=True, check=True)
    envs = {Path(p).name: Path(p) for p in json.loads(out.stdout)["envs"]}
    missing = [n for n in ("typhi", "typhi-abricate") if n not in envs]
    if missing:
        sys.exit(f"environment(s) not found: {missing}\n"
                 f"create them with:\n"
                 f"  conda env create -f environment.yml\n"
                 f"  conda env create -f environment-abricate.yml")
    return envs["typhi"], envs["typhi-abricate"]


def environment_for(prefix):
    env = os.environ.copy()
    env["PATH"] = f"{prefix / 'bin'}{os.pathsep}{env.get('PATH', '')}"
    return env


def binary(prefix, name):
    path = prefix / "bin" / name
    if not path.exists():
        sys.exit(f"{name} not found in {prefix}")
    return str(path)


# ---- result bookkeeping ----------------------------------------------------------------

def finished(path, kind):
    """True when the file is present and carries the header it should."""
    try:
        if path.stat().st_size == 0:
            return False
        with path.open() as handle:
            return handle.readline().split("\t")[0].strip() == HEADERS[kind]
    except OSError:
        return False


def digest(path):
    hasher = hashlib.md5()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            hasher.update(block)
    return hasher.hexdigest()


def stale_samples(present, index_path):
    """Which cached results were computed from a different assembly file.

    Results are cached per sample name, which is only safe while the assembly behind that
    name never changes. It does change here: the first 60 genomes were fetched from the
    consortium's figshare tarballs before that route turned out to be unusable, and the
    set is now taken from ENA, whose pipeline produces a different assembly of the same
    reads. Without this check, moving to the ENA assemblies would silently keep the old
    calls for any genome already processed, and the matrix would mix two assembly
    pipelines with nothing recording which rows came from which.

    So each sample's assembly is hashed and the hash stored next to the results. A changed
    hash means recompute.
    """
    recorded = {}
    if index_path.exists():
        for row in csv.DictReader(index_path.open(), delimiter="\t"):
            recorded[row["sample"]] = row["assembly_md5"]
    current = {sample: digest(path) for sample, path in present}
    stale = {s for s, h in current.items() if s in recorded and recorded[s] != h}
    return stale, current, recorded


def save_index(index_path, current, recorded, succeeded):
    """Record the assembly each result was computed from, keeping untouched entries."""
    merged = dict(recorded)
    for sample in succeeded:
        if sample in current:
            merged[sample] = current[sample]
    index_path.parent.mkdir(parents=True, exist_ok=True)
    with index_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample", "assembly_md5"])
        for sample in sorted(merged):
            writer.writerow([sample, merged[sample]])


def run_tool(command, env, outfile=None, timeout=1800):
    """Run one search. Returns (ok, message). Output is written only on success, so a
    failure cannot leave a half-written file that `finished()` would later accept."""
    try:
        result = subprocess.run(command, env=env, capture_output=True, text=True,
                                timeout=timeout)
    except subprocess.TimeoutExpired:
        return False, f"timed out after {timeout}s"
    if result.returncode != 0:
        tail = (result.stderr or result.stdout or "").strip().splitlines()
        return False, (tail[-1][:120] if tail else f"exit {result.returncode}")
    if outfile is not None:
        outfile.parent.mkdir(parents=True, exist_ok=True)
        outfile.write_text(result.stdout)
    return True, "ok"


# ---- the five searches -----------------------------------------------------------------

def run_amrfinder(sample, assembly, resdir, tools, threads, force):
    calls = resdir / "amrfinder" / f"{sample}.tsv"
    mutations = resdir / "amrfinder" / f"{sample}.mutations.tsv"
    if not force and finished(calls, "amrfinder") and finished(mutations, "amrfinder"):
        return "cached", ""
    calls.parent.mkdir(parents=True, exist_ok=True)

    # Written to temporary names and moved into place only on success, for the same reason
    # run_tool does not write output on failure.
    tmp_calls = calls.with_suffix(".tsv.partial")
    tmp_mutations = mutations.with_suffix(".tsv.partial")
    ok, message = run_tool([
        tools["amrfinder"],
        "--nucleotide", str(assembly),
        "--organism", ORGANISM,      # loads the 90 Salmonella point-mutation rules
        "--plus",                    # stress and virulence elements too; 04 filters these
        "--name", sample,
        "--threads", str(threads),
        "--mutation_all", str(tmp_mutations),
        "--output", str(tmp_calls),
    ], tools["env_typhi"])

    if not ok:
        tmp_calls.unlink(missing_ok=True)
        tmp_mutations.unlink(missing_ok=True)
        return "failed", message
    if not (finished(tmp_calls, "amrfinder") and finished(tmp_mutations, "amrfinder")):
        tmp_calls.unlink(missing_ok=True)
        tmp_mutations.unlink(missing_ok=True)
        return "failed", "produced no usable output"
    tmp_calls.replace(calls)
    tmp_mutations.replace(mutations)
    return "done", ""


def run_abricate(sample, assembly, resdir, tools, threads, force, databases):
    statuses = []
    for database in databases:
        out = resdir / "abricate" / database / f"{sample}.tsv"
        if not force and finished(out, "abricate"):
            statuses.append(("cached", database, ""))
            continue
        # ABRicate reads .gz directly; any2fasta handles the decompression.
        ok, message = run_tool([
            tools["abricate"], "--db", database, "--nopath", "--quiet",
            "--threads", str(threads), str(assembly),
        ], tools["env_abricate"], outfile=out)
        if ok and not finished(out, "abricate"):
            ok, message = False, "produced no usable output"
            out.unlink(missing_ok=True)
        statuses.append(("done" if ok else "failed", database, message))
    return statuses


def run_plasmidfinder(sample, assembly, resdir, tools, force, database_path):
    outdir = resdir / "plasmidfinder" / sample
    table = outdir / "results_tab.tsv"
    if not force and finished(table, "plasmidfinder"):
        return "cached", ""

    # PlasmidFinder will not take gzipped input, so it gets a decompressed copy that is
    # thrown away afterwards. It also needs its own output directory per genome: it writes
    # a `tmp/` of BLAST XML inside, which parallel genomes would otherwise overwrite.
    outdir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=f"pf_{sample.replace('#', '_')}_") as scratch:
        plain = Path(scratch) / "genome.fasta"
        with gzip.open(assembly, "rt") as src, plain.open("w") as dst:
            shutil.copyfileobj(src, dst)

        # `-j` is load-bearing. Without it PlasmidFinder 3.0.3 writes only its tmp/ of
        # BLAST XML and no results table at all, which looks like a silent success.
        # `-mp` must point at blastn: KMA is for reads, and on an assembly the tool calls
        # blastn with BLAST options, so a kma path here makes it fail.
        ok, message = run_tool([
            tools["plasmidfinder"],
            "-i", str(plain),
            "-o", str(outdir),
            "-p", str(database_path),
            "-mp", tools["blastn"],
            "-x",
            "-j", str(outdir / "result.json"),
        ], tools["env_typhi"])

    if ok and not finished(table, "plasmidfinder"):
        ok, message = False, "no results_tab.tsv written"
    shutil.rmtree(outdir / "tmp", ignore_errors=True)
    return ("done" if ok else "failed"), message


def looks_like_gzip(path):
    """Cheap check that a file is what its name claims.

    ENA has been seen to answer HTTP 200 with an HTML error page, which arrives as a
    791-byte `<!DOCTYPE HTML ...>` file named `.fasta.gz`. Two bytes settle it.
    """
    try:
        with path.open("rb") as handle:
            return handle.read(2) == b"\x1f\x8b"
    except OSError:
        return False


def planned_tools(skip, databases):
    """The labels this run will report per genome, used when a genome fails as a whole."""
    names = []
    if "amrfinder" not in skip:
        names.append("amrfinder")
    if "abricate" not in skip:
        names.extend(f"abricate:{database}" for database in databases)
    if "plasmidfinder" not in skip:
        names.append("plasmidfinder")
    return names


def process_sample(sample, assembly, resdir, tools, threads, force, databases,
                   database_path, skip):
    """All five searches for one genome. Returns (sample, [(tool, status, note), ...]).

    Nothing in here may raise. This runs in a worker thread, and an exception that escapes
    comes back out of `future.result()` and takes the whole run down with it. That is not
    hypothetical: the gzip is decompressed here in Python for PlasmidFinder, outside the
    subprocess error handling that covers the tools themselves, and one assembly that was
    an HTML error page rather than a genome aborted a 200-genome run at genome 185.
    Per-genome results already written survived, but the run had to be restarted, and a
    single bad input should never have been able to do that.
    """
    if not looks_like_gzip(assembly):
        note = ("not gzip; ENA can answer 200 with an HTML error page. "
                "Delete the file and re-run 02 to refetch it.")
        return sample, [(tool, "failed", note) for tool in planned_tools(skip, databases)]

    def attempt(function, *arguments):
        try:
            return function(*arguments)
        except Exception as exc:
            return "failed", f"{type(exc).__name__}: {exc}"

    results = []
    if "amrfinder" not in skip:
        status, note = attempt(run_amrfinder, sample, assembly, resdir, tools, threads,
                               force)
        results.append(("amrfinder", status, note))
    if "abricate" not in skip:
        try:
            for status, database, note in run_abricate(sample, assembly, resdir, tools,
                                                       threads, force, databases):
                results.append((f"abricate:{database}", status, note))
        except Exception as exc:
            note = f"{type(exc).__name__}: {exc}"
            results.extend((f"abricate:{d}", "failed", note) for d in databases)
    if "plasmidfinder" not in skip:
        status, note = attempt(run_plasmidfinder, sample, assembly, resdir, tools, force,
                               database_path)
        results.append(("plasmidfinder", status, note))
    return sample, results


# ---- provenance ------------------------------------------------------------------------

def record_provenance(path, tools, typhi, abricate_env, database_path, args):
    """Write down the versions and catalogue dates the calls came from.

    A resistance gene call means nothing without the database version behind it, and these
    change monthly. Without this file the numbers in the README cannot be reproduced or
    even interpreted a year from now.
    """
    def capture(command, env):
        try:
            out = subprocess.run(command, env=env, capture_output=True, text=True,
                                 timeout=180)
            return (out.stdout + out.stderr).strip()
        except (OSError, subprocess.TimeoutExpired) as exc:
            return f"unavailable ({exc})"

    amrfinder_db = capture([tools["amrfinder"], "--database_version"],
                           tools["env_typhi"])
    record = {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S %Z"),
        "organism_flag": ORGANISM,
        "note": ("--organism loads the point-mutation rules. Without it AMRFinderPlus "
                 "reports acquired genes only, with no warning."),
        "amrfinderplus": {
            "version": capture([tools["amrfinder"], "--version"], tools["env_typhi"]),
            "database": [l.strip() for l in amrfinder_db.splitlines()
                         if l.startswith("Database version")],
            "environment": str(typhi),
        },
        "abricate": {
            "version": capture([tools["abricate"], "--version"], tools["env_abricate"]),
            "databases_used": args.abricate_dbs,
            "database_listing": capture([tools["abricate"], "--list"],
                                        tools["env_abricate"]).splitlines(),
            "environment": str(abricate_env),
            "min_identity_default": 80,
            "min_coverage_default": 0,
            "caveat": ("CARD includes intrinsic efflux and regulatory genes. Filter to "
                       "acquired genes before comparing catalogues."),
        },
        "plasmidfinder": {
            "version": capture([tools["plasmidfinder"], "--version"], tools["env_typhi"]),
            "database_path": str(database_path),
            "database_commit": capture(
                ["git", "-C", str(database_path), "log", "-1", "--format=%H %ad"],
                os.environ.copy()),
            "search_program": "blastn (KMA applies to read input only)",
        },
        "parallelism": {"samples_in_parallel": args.jobs, "threads_per_tool": args.threads},
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(record, indent=2) + "\n")
    return record


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sheet", default=Path("data/sample_sheet.tsv"), type=Path)
    parser.add_argument("--assemblies", default=Path("data/assemblies"), type=Path)
    parser.add_argument("--resdir", default=Path("results"), type=Path)
    parser.add_argument("--plasmidfinder-db", default=Path("db/plasmidfinder_db"),
                        type=Path)
    parser.add_argument("--abricate-dbs", default=",".join(ABRICATE_DBS),
                        help=f"comma separated (default {','.join(ABRICATE_DBS)})")
    parser.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) // 2),
                        help="genomes in parallel (default: half the cores)")
    parser.add_argument("--threads", type=int, default=2,
                        help="threads given to each tool (default 2)")
    parser.add_argument("--skip", default="", help="tools to skip: amrfinder, abricate, "
                                                   "plasmidfinder")
    parser.add_argument("--limit", type=int, help="only the first N genomes, for testing")
    parser.add_argument("--force", action="store_true",
                        help="recompute even where results already exist")
    args = parser.parse_args()

    if not args.sheet.exists():
        sys.exit(f"{args.sheet} not found. Run 01_select_genomes.py first.")
    rows = list(csv.DictReader(args.sheet.open(), delimiter="\t"))
    databases = [d.strip() for d in args.abricate_dbs.split(",") if d.strip()]
    skip = {s.strip() for s in args.skip.split(",") if s.strip()}

    typhi, abricate_env = conda_prefixes()
    tools = {
        "amrfinder": binary(typhi, "amrfinder"),
        "plasmidfinder": binary(typhi, "plasmidfinder"),
        "blastn": binary(typhi, "blastn"),
        "abricate": binary(abricate_env, "abricate"),
        "env_typhi": environment_for(typhi),
        "env_abricate": environment_for(abricate_env),
    }
    if "plasmidfinder" not in skip and not (args.plasmidfinder_db / "config").exists():
        sys.exit(f"{args.plasmidfinder_db} does not look like a PlasmidFinder database "
                 f"(no config file). Clone and index it, or pass --skip plasmidfinder.")

    # ---- which genomes are actually here ----------------------------------------------
    present, absent = [], []
    for row in rows:
        path = args.assemblies / f"{row['sample']}.fasta.gz"
        (present if path.exists() else absent).append((row["sample"], path))
    # Checking that an assembly is really gzip costs two bytes per file, and knowing it
    # before two hours of tool runs rather than 185 genomes in is worth a great deal more.
    unusable = [(sample, path) for sample, path in present if not looks_like_gzip(path)]
    present = [(sample, path) for sample, path in present if looks_like_gzip(path)]

    print(f"{len(rows)} genomes in {args.sheet}")
    print(f"  {len(present)} assemblies present and readable, {len(absent)} still missing")
    if unusable:
        print(f"  {len(unusable)} file(s) are not gzip and are being skipped:")
        for sample, path in unusable:
            print(f"    {sample:<14} {path.stat().st_size} B  "
                  f"(ENA can answer 200 with an HTML error page)")
        print(f"  refetch them:  rm {' '.join(str(p) for _s, p in unusable)}  "
              f"&& python scripts/02_download_assemblies.py")
    if args.limit:
        present = present[:args.limit]
        print(f"  --limit {args.limit}: running only the first {len(present)}")
    if absent:
        print(f"  running on what is here; re-run after 02 finishes to pick up the rest")
    if not present:
        sys.exit("no assemblies found; run 02_download_assemblies.py first")

    searches = (0 if "amrfinder" in skip else 1) + \
               (0 if "abricate" in skip else len(databases)) + \
               (0 if "plasmidfinder" in skip else 1)
    print(f"  {searches} searches per genome, {args.jobs} genomes at a time, "
          f"{args.threads} threads each")
    print(f"  AMRFinderPlus with --organism {ORGANISM} "
          f"(without it, no point mutations are screened at all)\n")

    index_path = args.resdir / "assembly_index.tsv"
    stale, current_digests, recorded = stale_samples(present, index_path)
    if stale:
        print(f"  {len(stale)} genome(s) have a different assembly file than the cached "
              f"results were computed from;\n  those will be recomputed "
              f"({', '.join(sorted(stale)[:5])}"
              f"{' ...' if len(stale) > 5 else ''})\n")

    record = record_provenance(args.resdir / "tool_versions.json", tools, typhi,
                               abricate_env, args.plasmidfinder_db, args)
    print(f"AMRFinderPlus {record['amrfinderplus']['version']}, "
          f"database {'; '.join(record['amrfinderplus']['database']) or 'unknown'}")
    print(f"{record['abricate']['version']}, databases: {', '.join(databases)}")
    print(f"PlasmidFinder {record['plasmidfinder']['version']}, "
          f"db commit {record['plasmidfinder']['database_commit'][:12]}\n")

    # ---- run ---------------------------------------------------------------------------
    started = time.time()
    counts = collections.Counter()
    failures = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = {pool.submit(process_sample, sample, path, args.resdir, tools,
                               args.threads, args.force or sample in stale, databases,
                               args.plasmidfinder_db, skip): sample
                   for sample, path in present}
        succeeded = set()
        for n, future in enumerate(concurrent.futures.as_completed(futures), 1):
            # Second line of defence. process_sample is written not to raise, but one
            # genome must never be able to abort the other 199, so if it does raise
            # anyway that genome is recorded as failed and the run carries on.
            try:
                sample, results = future.result()
            except Exception as exc:
                sample = futures[future]
                results = [(tool, "failed", f"{type(exc).__name__}: {exc}")
                           for tool in planned_tools(skip, databases)]
            if all(status != "failed" for _tool, status, _note in results):
                succeeded.add(sample)
            for tool, status, note in results:
                counts[status] += 1
                if status == "failed":
                    failures.append(f"{sample}  {tool}: {note}")
                    print(f"  FAILED  {sample:<14} {tool:<24} {note}")
            if n % 10 == 0 or n == len(present):
                elapsed = time.time() - started
                rate = elapsed / n
                print(f"  [{n:>3}/{len(present)}] done={counts['done']} "
                      f"cached={counts['cached']} failed={counts['failed']}  "
                      f"{elapsed / 60:.1f} min elapsed, "
                      f"~{rate * (len(present) - n) / 60:.0f} min left", flush=True)

    save_index(index_path, current_digests, recorded, succeeded)

    print(f"\n{counts['done']} searches run, {counts['cached']} already present, "
          f"{counts['failed']} failed, in {(time.time() - started) / 60:.1f} min")
    print(f"Provenance: {args.resdir / 'tool_versions.json'}")
    print(f"Assembly fingerprints: {index_path}")

    if failures:
        print(f"\n{len(failures)} failure(s):", file=sys.stderr)
        for failure in failures[:20]:
            print(f"  {failure}", file=sys.stderr)
        if len(failures) > 20:
            print(f"  ... and {len(failures) - 20} more", file=sys.stderr)
        print("\nRe-running retries only what failed; finished results are kept.",
              file=sys.stderr)
        sys.exit(1)

    if absent or unusable:
        waiting = len(absent) + len(unusable)
        print(f"\n{waiting} genome(s) have no usable assembly yet. Fix those in 02 and "
              f"re-run; this script picks up where it left off.")
        sys.exit(1)
    print("\nAll genomes called by all tools. Next: 04_build_matrix.py")


if __name__ == "__main__":
    main()
