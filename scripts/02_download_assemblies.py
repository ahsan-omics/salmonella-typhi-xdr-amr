#!/usr/bin/env python3
"""Fetch an assembly for each of the 200 genomes in the sample sheet, from ENA.

WHY ENA AND NOT FIGSHARE
------------------------
The consortium publishes its own 13,000 assemblies on figshare, bundled into 82 tarballs
split by genotype. These 200 genomes sit in just two of them, `gt4.3.1.1.P1.tar` (1.05 GB)
and `gt4.3.1.1.tar` (3.70 GB). That was the original plan. Both routes work; ENA is 50 times
faster, and the cost of choosing it is documented at the bottom of this docstring.

A warning first, because it nearly put a false claim in the design document. The first
measurements ran over a VPN and said figshare was unusable: 364 B/s, parallel range requests
answered 403 Forbidden, 126 days for the 3.70 GB tarball. With the VPN switched off, same
commands and same machine, figshare was 58 times faster and the 403s vanished. The VPN was
the bottleneck, not the host.

    measured 2026-11-26                over VPN      VPN off
    speed.cloudflare.com                4.9 MB/s     10.1 MB/s
    figshare, single stream              364 B/s       21 KB/s
    figshare, 6 parallel ranges       403, no data    145 KB/s together
    ENA, single stream                  4.3 KB/s       58 KB/s

Worth remembering whenever a public archive looks dead.

The real comparison, VPN off:

    figshare, 12 parallel ranges     4.75 GB     199 KB/s    7.1 hours
    ENA, 12 parallel files            311 MB     559 KB/s    9 minutes

Pulling only the wanted members out of a tarball was considered and rejected: the 200 are
only ~300 MB of the 4.75 GB, but a tar has no index, so finding member N+1 requires member
N's header. The walk is strictly sequential, and ~2,400 hops at figshare's 3.5 s
time-to-first-byte is slower than downloading the whole archive.

ENA throttles per connection rather than per account, so concurrency is the whole trick.

WHAT IS DIFFERENT ABOUT THESE ASSEMBLIES
----------------------------------------
They are **not the consortium's assemblies**. They come from ENA's own assembly pipeline
(`analysis_type=SEQUENCE_ASSEMBLY`, `center_name=EMBL-EBI`, study PRJEB87781) run on the
same submitted reads. Compared against the consortium's published figures for the same
isolates they are consistently more fragmented, by about 15 contigs:

    sample        ENA   consortium
    28933_2#128    70       55
    28933_2#15     77       60
    28933_2#12     65       55

Total length is unchanged at ~4.75 Mb, and N50 is ~200 kb against AMR genes of 1-2 kb, so
genes are not being split; the extra contigs are small. The honest caveat is that a gene
straddling a contig break is slightly more likely here, which can only cause false
negatives, never false positives, and it applies equally to both groups.

Every genome therefore comes from one source. Mixing the two pipelines inside one analysis
would put an assembly difference inside the case/control contrast, so the script refuses to
run if assemblies from another source are sitting in the output directory.

Each file is checked rather than assumed: valid gzip, parseable FASTA, and a total length in
the range a Typhi genome should be. The contig count is reported against the consortium's
figure but not enforced, for the reason above.
"""

import argparse
import collections
import concurrent.futures
import csv
import gzip
import hashlib
import json
import subprocess
import sys
import urllib.parse
import urllib.request
from pathlib import Path

ENA_SEARCH = "https://www.ebi.ac.uk/ena/portal/api/search"
USER_AGENT = "typhi-amr-calls"

# A Typhi genome is about 4.8 Mb. Anything far outside this is not one.
MIN_GENOME_BP = 4_000_000
MAX_GENOME_BP = 5_600_000

# Beyond this ENA stops being faster and starts refusing connections.
MAX_PARALLEL = 16


def human(n):
    for unit in ("B", "KB", "MB", "GB"):
        if n < 1024 or unit == "GB":
            return f"{n:.0f} {unit}" if unit == "B" else f"{n:.1f} {unit}"
        n /= 1024


def md5sum(path):
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


# ---- resolving accessions to URLs ------------------------------------------------------

def ena_lookup(secondary_accessions, batch=40):
    """Map each ERS sample accession to its assembly file on ENA.

    Two details cost an hour to find, so they are written down. The `filereport` endpoint
    takes only one accession at a time for `result=analysis`; bulk lookups have to go
    through `search` with an OR query. And in `search` the field `sample_accession` means
    the SAMEA BioSample id, not the ERS accession the sample sheet carries, so querying
    `sample_accession="ERS..."` returns an empty table rather than an error.
    `secondary_sample_accession` is the field that matches an ERS.
    """
    fields = ("analysis_accession,sample_accession,secondary_sample_accession,"
              "analysis_type,submitted_ftp,submitted_bytes,submitted_md5")
    found = {}
    accessions = sorted(set(secondary_accessions))
    for start in range(0, len(accessions), batch):
        chunk = accessions[start:start + batch]
        query = " OR ".join(f'secondary_sample_accession="{a}"' for a in chunk)
        params = urllib.parse.urlencode({
            "result": "analysis", "query": query, "fields": fields,
            "format": "tsv", "limit": "0"})
        request = urllib.request.Request(f"{ENA_SEARCH}?{params}",
                                        headers={"User-Agent": USER_AGENT})
        with urllib.request.urlopen(request, timeout=180) as response:
            rows = list(csv.DictReader(response.read().decode().splitlines(),
                                       delimiter="\t"))
        for row in rows:
            if row.get("analysis_type") != "SEQUENCE_ASSEMBLY":
                continue
            # One isolate can carry several analyses. Keep the first assembly seen; they
            # are the same pipeline on the same reads.
            found.setdefault(row["secondary_sample_accession"], row)
        print(f"  resolved {min(start + batch, len(accessions)):>4}/{len(accessions)}",
              flush=True)
    return found


def build_manifest(rows, path, refresh):
    """Resolve every sample to a URL once and cache it; ENA lookups are slow."""
    if path.exists() and not refresh:
        manifest = list(csv.DictReader(path.open(), delimiter="\t"))
        if len(manifest) == len(rows):
            print(f"Using cached {path} ({len(manifest)} entries)")
            return manifest
        print(f"{path} covers {len(manifest)} of {len(rows)} samples, re-resolving")

    print(f"Resolving {len(rows)} samples against ENA:")
    found = ena_lookup([r["sample_accession"] for r in rows])

    manifest, missing = [], []
    for row in rows:
        hit = found.get(row["sample_accession"])
        if not hit:
            missing.append(row["sample"])
            continue
        manifest.append({
            "sample": row["sample"],
            "group": row["group"],
            "sample_accession": row["sample_accession"],
            "analysis_accession": hit["analysis_accession"],
            "url": "https://" + hit["submitted_ftp"],
            "bytes": hit["submitted_bytes"],
            "md5": hit["submitted_md5"],
            "tgc_contigs": row.get("contigs", ""),
        })

    if missing:
        print(f"\n  {len(missing)} sample(s) have no assembly in ENA: "
              f"{', '.join(missing[:8])}{' ...' if len(missing) > 8 else ''}",
              file=sys.stderr)
        print("  These would have to come from the figshare tarballs. If there are only a "
              "few,\n  the cleanest fix is to re-run 01 with a different --seed and pick "
              "replacements.", file=sys.stderr)

    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", lineterminator="\n",
                                fieldnames=list(manifest[0]))
        writer.writeheader()
        writer.writerows(manifest)
    print(f"\nWrote {path} ({len(manifest)} entries)")
    return manifest


# ---- downloading -----------------------------------------------------------------------

def fetch_one(entry, outdir):
    """Download one assembly, resuming a partial file, and return (sample, status, note).

    `curl -C -` continues from whatever is on disk. ENA serves these over plain HTTPS with
    no signed URL, so unlike figshare the address does not expire and a resume is just a
    Range request.
    """
    sample = entry["sample"]
    destination = outdir / f"{sample}.fasta.gz"
    expected = int(entry["bytes"]) if entry["bytes"].isdigit() else 0
    have = destination.stat().st_size if destination.exists() else 0

    if expected and have == expected:
        return sample, "present", human(have)

    # A file longer than advertised is corrupt, not resumable; start it again.
    if expected and have > expected:
        destination.unlink()
        have = 0

    result = subprocess.run(
        ["curl", "-sS", "--fail", "--location",
         "--retry", "5", "--retry-delay", "5", "--retry-all-errors",
         "--connect-timeout", "60", "--max-time", "900",
         "--speed-limit", "300", "--speed-time", "120",
         "-C", "-", "-o", str(destination), entry["url"]],
        capture_output=True, text=True)

    now = destination.stat().st_size if destination.exists() else 0
    if expected and now < expected:
        note = f"{human(now)} of {human(expected)}"
        if result.stderr.strip():
            note += f" ({result.stderr.strip().splitlines()[-1][:60]})"
        return sample, "partial", note
    if result.returncode != 0 and not now:
        return sample, "failed", (result.stderr.strip().splitlines() or ["no data"])[-1][:70]

    # ENA publishes an md5 per file, so a mangled transfer can be caught exactly rather
    # than guessed at from the size. A resume that stitched together two partial responses
    # is the realistic way to end up with the right length and the wrong bytes, so the
    # file is removed and the next run starts it clean.
    if len(entry["md5"]) == 32 and md5sum(destination) != entry["md5"]:
        destination.unlink()
        return sample, "failed", "md5 mismatch, deleted so the next run refetches it"
    return sample, "downloaded", human(now)


def download_all(manifest, outdir, jobs):
    outdir.mkdir(parents=True, exist_ok=True)
    todo = []
    for entry in manifest:
        path = outdir / f"{entry['sample']}.fasta.gz"
        expected = int(entry["bytes"]) if entry["bytes"].isdigit() else 0
        if expected and path.exists() and path.stat().st_size == expected:
            continue
        todo.append(entry)

    done = len(manifest) - len(todo)
    if not todo:
        print(f"\nAll {len(manifest)} assemblies already on disk.")
        return 0
    size = sum(int(e["bytes"]) for e in todo if e["bytes"].isdigit())
    print(f"\n{done} already complete, {len(todo)} to fetch ({human(size)}) "
          f"with {jobs} parallel connections")
    print("  ENA throttles each connection, not the account, so this is the one knob that "
          "matters.\n")

    counts = collections.Counter()
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
        futures = {pool.submit(fetch_one, e, outdir): e for e in todo}
        for n, future in enumerate(concurrent.futures.as_completed(futures), 1):
            sample, status, note = future.result()
            counts[status] += 1
            if status in ("partial", "failed"):
                print(f"  [{n:>3}/{len(todo)}] {status:<10} {sample:<14} {note}")
            elif n % 10 == 0 or n == len(todo):
                print(f"  [{n:>3}/{len(todo)}] ok={counts['downloaded']} "
                      f"partial={counts['partial']} failed={counts['failed']}", flush=True)
    return counts["partial"] + counts["failed"]


# ---- verification ----------------------------------------------------------------------

def check_assembly(path):
    """Valid gzip, real sequence, and a length a Typhi genome could have."""
    try:
        contigs, total = 0, 0
        with gzip.open(path, "rt") as handle:
            for line in handle:
                if line.startswith(">"):
                    contigs += 1
                else:
                    total += len(line.strip())
    except (OSError, EOFError) as exc:
        return None, None, f"unreadable ({type(exc).__name__})"
    if contigs == 0:
        return contigs, total, "no sequences"
    if not MIN_GENOME_BP <= total <= MAX_GENOME_BP:
        return contigs, total, f"length {total:,} bp outside the Typhi range"
    return contigs, total, None


def verify(manifest, outdir, max_contigs=150):
    print("\nChecking every assembly:")
    problems, lengths, contig_deltas, fragmented = [], [], [], []
    for entry in manifest:
        path = outdir / f"{entry['sample']}.fasta.gz"
        if not path.exists():
            problems.append(f"{entry['sample']}: not downloaded")
            continue
        if len(entry["md5"]) == 32 and md5sum(path) != entry["md5"]:
            # Distinguish a short transfer from something that is not an assembly at all.
            # ENA has been seen to answer 200 with an HTML error page, which `curl --fail`
            # cannot catch, so a 791-byte file of `<!DOCTYPE HTML ...>` lands on disk
            # looking like a download. Saying "md5 mismatch" sends you looking for
            # corruption when the real answer is that the server never sent a genome.
            head = path.open("rb").read(2)
            if head != b"\x1f\x8b":
                problems.append(f"{entry['sample']}: not gzip at all "
                                f"({path.stat().st_size} B, starts {head!r}) "
                                f"- ENA served an error page, delete it and re-run")
            else:
                problems.append(f"{entry['sample']}: md5 does not match ENA's "
                                f"({human(path.stat().st_size)} of "
                                f"{human(int(entry['bytes']))})")
            continue
        contigs, total, fault = check_assembly(path)
        if fault:
            problems.append(f"{entry['sample']}: {fault}")
            continue
        lengths.append(total)
        if contigs > max_contigs:
            fragmented.append((entry["sample"], entry["group"], contigs,
                               entry["tgc_contigs"]))
        if entry["tgc_contigs"].strip().isdigit():
            contig_deltas.append(contigs - int(entry["tgc_contigs"]))

    print(f"  {len(lengths)}/{len(manifest)} passed")
    if lengths:
        print(f"  genome length: {min(lengths):,} to {max(lengths):,} bp, "
              f"median {sorted(lengths)[len(lengths) // 2]:,}")
    if contig_deltas:
        ordered = sorted(contig_deltas)
        print(f"  contigs vs the consortium's own assemblies: "
              f"median {ordered[len(ordered) // 2]:+d}, "
              f"range {ordered[0]:+d} to {ordered[-1]:+d}")
        print("  (expected: ENA's pipeline is more fragmented. Not an error. See the "
              "module docstring.)")

    # Reported, not excluded. Dropping a genome is an analysis decision and belongs in 04
    # with the rule written down, not buried in a download script. But it has to be
    # surfaced here, because the only place a 10x fragmented assembly is cheap to notice
    # is next to the other 199.
    if fragmented:
        print(f"\n  {len(fragmented)} assembly(ies) above {max_contigs} contigs:")
        for sample, group, contigs, tgc in fragmented:
            print(f"    {sample:<14} {group:<8} {contigs} contigs "
                  f"(consortium reported {tgc or 'NA'})")
        print("  A gene is likelier to straddle a contig break here, which costs "
              "sensitivity.\n  04_build_matrix.py applies the exclusion rule; this is "
              "only the warning.")
    return problems


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sheet", default=Path("data/sample_sheet.tsv"), type=Path)
    parser.add_argument("--outdir", default=Path("data/assemblies"), type=Path)
    parser.add_argument("--manifest", default=Path("data/ena_manifest.tsv"), type=Path)
    parser.add_argument("--jobs", type=int, default=12,
                        help=f"parallel connections, max {MAX_PARALLEL} (default 12)")
    parser.add_argument("--refresh-manifest", action="store_true",
                        help="re-resolve accessions against ENA")
    parser.add_argument("--check-only", action="store_true",
                        help="verify what is on disk and stop")
    parser.add_argument("--max-contigs", type=int, default=150,
                        help="warn above this many contigs (default 150; the median here "
                             "is 76 and the 95th percentile 96)")
    parser.add_argument("--allow-mixed-sources", action="store_true",
                        help="proceed even if non-ENA assemblies are in the output "
                             "directory. Only for inspecting, never for the analysis.")
    args = parser.parse_args()
    args.jobs = max(1, min(args.jobs, MAX_PARALLEL))

    if not args.sheet.exists():
        sys.exit(f"{args.sheet} not found. Run 01_select_genomes.py first.")
    rows = list(csv.DictReader(args.sheet.open(), delimiter="\t"))
    print(f"{len(rows)} genomes in {args.sheet}")

    manifest = build_manifest(rows, args.manifest, args.refresh_manifest)
    if not manifest:
        sys.exit("nothing resolved against ENA; cannot continue")

    # ---- refuse to mix assembly pipelines ----------------------------------------------
    # Files already here from the figshare tarballs are the consortium's own assemblies.
    # Analysing 60 of those alongside 140 from ENA would put an assembly difference inside
    # the case/control contrast, and every XDR/non-XDR result would be partly an artefact
    # of which pipeline produced the genome.
    #
    # Identifying them is exact rather than heuristic. ENA's md5 settles whether a file is
    # the ENA one, and for anything that is not, the consortium published a contig count
    # per isolate: a file whose count lands within 2 of that figure is theirs, since ENA's
    # pipeline runs about 15 contigs higher. Partly downloaded ENA files fail the md5 but
    # do not look like the consortium's either, so they are left alone to resume.
    by_sample = {e["sample"]: e for e in manifest}
    foreign = []
    if args.outdir.exists():
        for path in sorted(args.outdir.glob("*.fasta.gz")):
            entry = by_sample.get(path.name[:-len(".fasta.gz")])
            if entry is None:
                continue
            if len(entry["md5"]) == 32 and md5sum(path) == entry["md5"]:
                continue                                   # it is the ENA assembly
            contigs, _total, fault = check_assembly(path)
            if fault or not entry["tgc_contigs"].strip().isdigit():
                continue                                   # partial or unidentifiable
            if abs(contigs - int(entry["tgc_contigs"])) <= 2:
                foreign.append(path)

    if foreign and not args.allow_mixed_sources:
        print(f"\n{len(foreign)} assembly file(s) in {args.outdir} are not the ENA ones "
              f"and look complete.", file=sys.stderr)
        print("These are almost certainly the consortium's assemblies from the figshare "
              "tarballs.", file=sys.stderr)
        print("Mixing two assembly pipelines inside one case/control comparison would "
              "confound it.\n", file=sys.stderr)
        print("Move them aside and re-run, keeping them for the optional cross-check "
              "described\nin DESIGN.md:\n", file=sys.stderr)
        print(f"  mkdir -p {args.outdir.parent}/assemblies_tgc", file=sys.stderr)
        print(f"  mv {args.outdir}/*.fasta.gz {args.outdir.parent}/assemblies_tgc/",
              file=sys.stderr)
        sys.exit(1)

    incomplete = 0
    if not args.check_only:
        incomplete = download_all(manifest, args.outdir, args.jobs)

    problems = verify(manifest, args.outdir, args.max_contigs)
    if problems:
        print(f"\n{len(problems)} problem(s):", file=sys.stderr)
        for problem in problems[:20]:
            print(f"  {problem}", file=sys.stderr)
        if len(problems) > 20:
            print(f"  ... and {len(problems) - 20} more", file=sys.stderr)
        print("\nRe-run to continue; partial files resume rather than restart.",
              file=sys.stderr)
        sys.exit(1)
    if incomplete:
        print(f"\n{incomplete} transfer(s) did not finish. Re-run to continue.")
        sys.exit(1)

    provenance = args.outdir.parent / "assembly_provenance.json"
    provenance.write_text(json.dumps({
        "source": "ENA analysis records (SEQUENCE_ASSEMBLY, center EMBL-EBI, PRJEB87781)",
        "not": "the Global Typhoid Genomics Consortium's own figshare assemblies",
        "why": "both sources work; ENA is 311 MB in ~9 min against 4.75 GB in ~7.1 h from "
               "figshare. See the script docstring for the measurements.",
        "caveat": "ENA's pipeline is ~15 contigs more fragmented at the same total length. "
                  "Applies equally to both groups.",
        "n": len(manifest),
        "manifest": str(args.manifest),
    }, indent=2) + "\n")

    print(f"\nAll {len(manifest)} assemblies present and verified.")
    print(f"Provenance written to {provenance}")


if __name__ == "__main__":
    main()
