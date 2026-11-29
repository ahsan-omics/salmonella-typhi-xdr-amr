#!/usr/bin/env python3
"""Turn four tools' output into comparable presence/absence matrices.

Script 03 produced five result files per genome in four different formats with four
different naming conventions. Nothing can be compared until those are reconciled, and how
they are reconciled decides the answer. This script does that reconciliation explicitly and
writes down every judgement it makes, so that a disagreement reported by 05 is a real
disagreement between tools and not an artefact of this file.

Four things have to be solved. Each is a decision, not a detail.

1. NAMES
--------
The same gene, in one genome, from four sources:

    AMRFinderPlus   blaCTX-M-15     qnrS1     blaTEM-1      aph(3'')-Ib
    CARD            CTX-M-15        QnrS1     TEM-1         APH(3'')-Ib
    ResFinder       blaCTX-M-15_1   qnrS1_1   blaTEM-1B_1   aph(3'')-Ib_?
    PlasmidFinder   IncY            (ABRicate's copy says IncY_1)

So: case differs, ResFinder appends an allele number, CARD drops the `bla` prefix on
beta-lactamases, and ResFinder sometimes carries a subtype letter AMRFinderPlus does not
(`blaTEM-1B` against `blaTEM-1`). The rules below are applied in order and each one is
narrow enough to state. Anything the rules cannot reconcile is written to
`name_reconciliation.tsv` rather than quietly dropped, because a name that fails to match
looks exactly like a tool that missed a gene, and the two must never be confused.

2. CARD'S SCOPE
---------------
CARD catalogues intrinsic efflux and regulatory genes as well as acquired ones. On these
genomes it reports `acrB`, `TolC`, `marA`, `H-NS` and 16 others in all 200, at 81-98%
identity. Those are genes every Salmonella has. Counting them as resistance calls would
make CARD look wildly more sensitive than AMRFinderPlus when the two are simply cataloguing
different things.

They are separated here by a rule derived from the data rather than a hand-written list:

    intrinsic  :=  present in >= 99% of genomes
                   AND never typed as an acquired AMR gene by AMRFinderPlus

Measured, the prevalence distribution has a clean gap exactly where that rule cuts. Twenty
genes sit at 200/200; the next most common acquired gene is at 193/200, and nothing lies
between. The derived set and the evidence for each member go to `intrinsic_genes.tsv` so the
rule can be checked rather than trusted.

`qacEdelta1` is the instructive near-miss. It is in 193 genomes at 100% identity, it travels
with `sul1` on the class 1 integron, and it is genuinely acquired. The prevalence rule
correctly leaves it in the acquired set. AMRFinderPlus does find it, but types it
STRESS/BIOCIDE rather than AMR, so a naive `Type == "AMR"` filter makes AMRFinderPlus look
like it missed a gene present in 193 genomes. It did not. Biocide and stress elements are
therefore kept as their own class.

3. THRESHOLDS, AND WHY COVERAGE ALONE IS NOT ENOUGH
---------------------------------------------------
Each tool applies its own defaults and they differ. PlasmidFinder's coverage floor is 60%,
and that one number produced the project's most eye-catching false result: IncQ1 in 153 of
199 genomes, in both groups, by standalone PlasmidFinder and by nobody else. Every one of
those hits is 100% identity at exactly 66.5% coverage, 529 bp of a 796 bp template.

The obvious fix is a uniform coverage floor, and **the obvious fix is wrong.** Applied
alone it also deletes real genes. `sul2` is the counter-example: in 19 genomes it is called
at 72.69% coverage and 100% identity, which looks like the same kind of partial junk. It is
not. Measured:

    sul2  at 72.7%  sits on a 594 bp contig, spanning bases 2 to 593
    IncQ1 at 66.5%  sits on a 4,607 bp contig, spanning 106 to 634

The sul2 hit fills its entire contig with one or two bases to spare at each end: the gene is
really there and the assembler broke in the middle of it. The IncQ1 hit has nearly four
kilobases of sequence after it, so nothing truncated it; only two thirds of that replicon is
present in the genome at all. Across all 153 IncQ1 hits the distance to the nearer contig
edge is 103 to 106 bases and **not one is within 50**, while sul2's partials are at 1 to 2.

So coverage cannot separate them and distance to the contig edge can. Every call is
annotated with `bp_to_contig_edge`, and a call clears the floor when

    identity >= floor  AND  (coverage >= floor  OR  the hit runs off the contig end)

This matters beyond these two genes. The assemblies are ENA's, about 15 contigs more
fragmented than the consortium's, so truncated genes are exactly the error this project is
most exposed to. A plain coverage floor would have quietly thrown them away and called it
rigour.

Nothing is deleted either way: the long table keeps every call with its own `passes` flag,
and matrices are written at both the tool defaults (`raw`) and this floor (`strict`).

4. ONE GENE, TWO ROWS
---------------------
`29136_1#271` reports `blaCTX-M-15` twice, on two contigs. That is one gene split by an
assembly break, not two copies, and it is why these matrices are presence/absence and never
counts.

POINT MUTATIONS
---------------
Only AMRFinderPlus screens these. Two files matter and they answer different questions. The
calls file says which resistance mutations were found. The `--mutation_all` file records
every position that was screened, tagging each `[WILDTYPE]` (reference residue present),
`[UNKNOWN]` (a change of no known significance) or untagged (a known resistance mutation).
Without the second file there is no way to distinguish "screened and negative" from "never
looked at", and the two mean very different things when a tool reports nothing.
"""

import argparse
import collections
import csv
import gzip
import json
import re
import sys
from pathlib import Path

import pandas as pd

# ---- name normalisation ----------------------------------------------------------------

# Families where CARD omits the `bla` prefix that AMRFinderPlus and ResFinder carry.
BETA_LACTAMASE_STEMS = (
    "ctx-m", "tem", "shv", "oxa", "cmy", "ampc", "imp", "ndm", "kpc", "vim", "ges",
    "per", "veb", "dha", "fox", "act", "mir", "mox", "ctx", "cfx",
)

# Cross-catalogue synonyms that no rule can derive, kept short and each one justified.
SYNONYMS = {
    # The Salmonella chromosomal aminoglycoside acetyltransferase. CARD and ResFinder
    # curate it under different allele names; both are the same intrinsic gene.
    "aac(6')-iy": "aac(6')-iaa",
}

ORGANISM_PREFIX = re.compile(r"^(?:escherichia_coli|salmonella|klebsiella|enterobacter)_")

# `_1` from ResFinder (`catA1_1`), and `_1_pHCM2` from ABRicate's PlasmidFinder copy, whose
# names run `<replicon>_<allele>_<accession>`. The digits after the first underscore are
# what makes this safe: point mutations are named `gyrA_S83F`, where the segment after the
# underscore starts with a letter, so they are left alone.
ALLELE_SUFFIX = re.compile(r"_\d+(?:_.+)?$")
TRAILING_LETTER = re.compile(r"^(bla\S*?-\d+)[a-z]$")


def normalise(raw, collapse_allele_letters=True):
    """Map a tool's gene name onto a comparable form. Rules applied in order."""
    name = raw.strip().lower()
    name = ORGANISM_PREFIX.sub("", name)          # escherichia_coli_acra -> acra
    while ALLELE_SUFFIX.search(name):             # blactx-m-15_1 -> blactx-m-15
        name = ALLELE_SUFFIX.sub("", name)
    for stem in BETA_LACTAMASE_STEMS:             # ctx-m-15 -> blactx-m-15
        if name.startswith(stem) and not name.startswith("bla"):
            name = "bla" + name
            break
    if collapse_allele_letters:                   # blatem-1b -> blatem-1
        match = TRAILING_LETTER.match(name)
        if match:
            name = match.group(1)
    return SYNONYMS.get(name, name)


# ---- readers ---------------------------------------------------------------------------

def coverage_from_lengths(text):
    """PlasmidFinder reports 'Query / Template length' as e.g. '529 / 796'."""
    try:
        query, template = (int(part.strip()) for part in text.split("/"))
        return 100.0 * query / template if template else None
    except (ValueError, ZeroDivisionError):
        return None


def number(value):
    try:
        return float(str(value).strip())
    except (TypeError, ValueError):
        return None


def _first_number(text, index):
    """PlasmidFinder writes its hit bounds as '3131..3895'."""
    found = re.findall(r"\d+", str(text))
    return float(found[index]) if len(found) > index else None


def contig_lengths(sample, assemblies):
    """Length of every contig in one assembly, keyed by its first-token name.

    ENA's headers already carry `len=4607`, which is used when present; otherwise the
    sequence is counted. The tools report only the first token of the header, so that is
    the key.
    """
    path = assemblies / f"{sample}.fasta.gz"
    if not path.exists():
        return {}
    lengths, name, declared, total = {}, None, None, 0
    try:
        with gzip.open(path, "rt") as handle:
            for line in handle:
                if line.startswith(">"):
                    if name is not None:
                        lengths[name] = declared or total
                    header = line[1:].strip()
                    name = header.split()[0] if header else ""
                    match = re.search(r"\blen=(\d+)\b", header)
                    declared = int(match.group(1)) if match else None
                    total = 0
                else:
                    total += len(line.strip())
            if name is not None:
                lengths[name] = declared or total
    except OSError:
        return {}
    return {name: length for name, length in lengths.items() if length}


def read_amrfinder(resdir, sample):
    """Acquired genes, point mutations, and stress/biocide elements, kept apart."""
    path = resdir / "amrfinder" / f"{sample}.tsv"
    records = []
    if not path.exists():
        return records
    for row in csv.DictReader(path.open(), delimiter="\t"):
        kind = row.get("Type", "")
        subtype = row.get("Subtype", "")
        if kind == "AMR" and subtype == "POINT":
            feature_class = "point"
        elif kind == "AMR":
            feature_class = "acquired"
        elif kind == "STRESS":
            # qacEdelta1 lives here. Kept so 05 does not score a classification
            # difference as a missed gene.
            feature_class = "stress"
        else:
            continue                                       # VIRULENCE, not this project
        records.append({
            "sample": sample, "source": "amrfinder", "feature_class": feature_class,
            "raw_name": row["Element symbol"],
            "identity": number(row.get("% Identity to reference")),
            "coverage": number(row.get("% Coverage of reference")),
            "drug_class": row.get("Class", ""),
            "method": row.get("Method", ""),
            "contig": row.get("Contig id", "").split()[0] if row.get("Contig id") else "",
            "hit_start": number(row.get("Start")),
            "hit_end": number(row.get("Stop")),
        })
    return records


def read_mutations_screened(resdir, sample):
    """Every position AMRFinderPlus screened, and what it found there.

    The bracket tag in `Element name` carries the verdict: `[WILDTYPE]` means the reference
    residue is present, `[UNKNOWN]` a change of no established significance, and no tag at
    all a known resistance mutation.
    """
    path = resdir / "amrfinder" / f"{sample}.mutations.tsv"
    records = []
    if not path.exists():
        return records
    for row in csv.DictReader(path.open(), delimiter="\t"):
        description = row.get("Element name", "")
        if "[WILDTYPE]" in description:
            status = "wildtype"
        elif "[UNKNOWN]" in description:
            status = "unknown"
        else:
            status = "mutant"
        records.append({
            "sample": sample, "mutation": row["Element symbol"], "status": status,
            "drug_class": row.get("Class", ""),
        })
    return records


def read_abricate(resdir, sample, database, source, feature_class):
    path = resdir / "abricate" / database / f"{sample}.tsv"
    records = []
    if not path.exists():
        return records
    for row in csv.DictReader(path.open(), delimiter="\t"):
        if not row.get("GENE"):
            continue
        records.append({
            "sample": sample, "source": source, "feature_class": feature_class,
            "raw_name": row["GENE"],
            "identity": number(row.get("%IDENTITY")),
            "coverage": number(row.get("%COVERAGE")),
            "drug_class": row.get("RESISTANCE", ""),
            "method": "",
            "contig": row.get("SEQUENCE", "").split()[0] if row.get("SEQUENCE") else "",
            "hit_start": number(row.get("START")),
            "hit_end": number(row.get("END")),
        })
    return records


def read_plasmidfinder(resdir, sample):
    path = resdir / "plasmidfinder" / sample / "results_tab.tsv"
    records = []
    if not path.exists():
        return records
    for row in csv.DictReader(path.open(), delimiter="\t"):
        if not row.get("Plasmid"):
            continue
        records.append({
            "sample": sample, "source": "plasmidfinder", "feature_class": "replicon",
            "raw_name": row["Plasmid"],
            "identity": number(row.get("Identity")),
            "coverage": coverage_from_lengths(row.get("Query / Template length", "")),
            "drug_class": "",
            "method": "",
            "contig": row.get("Contig", "").split()[0],
            "hit_start": _first_number(row.get("Position in contig", ""), 0),
            "hit_end": _first_number(row.get("Position in contig", ""), 1),
        })
    return records


# ---- intrinsic gene derivation ---------------------------------------------------------

def derive_intrinsic(frame, n_samples, prevalence):
    """Genes in nearly every genome that AMRFinderPlus does not call acquired.

    Returns (set of normalised names, evidence rows). The threshold is checked against the
    actual distribution and the gap around it is reported, because a prevalence rule is only
    safe where there is a gap; if acquired genes ever sat just above the cut this would
    silently discard real findings.
    """
    acquired_by_amrfinder = set(
        frame.loc[(frame["source"] == "amrfinder")
                  & (frame["feature_class"] == "acquired"), "feature"])

    catalogue = frame[frame["feature_class"].isin(["acquired", "stress"])]
    counts = (catalogue.groupby("feature")["sample"].nunique()
              .sort_values(ascending=False))

    cut = prevalence * n_samples
    intrinsic, evidence = set(), []
    for feature, seen in counts.items():
        is_intrinsic = seen >= cut and feature not in acquired_by_amrfinder
        if is_intrinsic:
            intrinsic.add(feature)
        evidence.append({
            "feature": feature, "genomes": int(seen),
            "fraction": round(seen / n_samples, 4),
            "amrfinder_calls_acquired": feature in acquired_by_amrfinder,
            "classified": "intrinsic" if is_intrinsic else "acquired",
        })

    # How safe is the cut? Report the nearest value on each side of it.
    above = [e["genomes"] for e in evidence if e["classified"] == "intrinsic"]
    below = [e["genomes"] for e in evidence if e["classified"] == "acquired"]
    gap = (min(above) if above else None, max(below) if below else None)
    return intrinsic, evidence, gap


# ---- matrices --------------------------------------------------------------------------

def presence_matrix(frame, samples, source, feature_class, strict):
    """Wide 0/1, one row per genome, one column per feature. Never counts: see docstring."""
    subset = frame[(frame["source"] == source)
                   & (frame["feature_class"] == feature_class)]
    if strict:
        subset = subset[subset["passes"]]
    if subset.empty:
        return pd.DataFrame(index=pd.Index(samples, name="sample"))
    wide = (subset.assign(present=1)
            .pivot_table(index="sample", columns="feature", values="present",
                         aggfunc="max", fill_value=0))
    wide = wide.reindex(samples, fill_value=0)
    wide.index.name = "sample"
    return wide.astype(int)[sorted(wide.columns)]


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sheet", default=Path("data/sample_sheet.tsv"), type=Path)
    parser.add_argument("--resdir", default=Path("results"), type=Path)
    parser.add_argument("--outdir", default=Path("results/matrix"), type=Path)
    parser.add_argument("--min-identity", type=float, default=90.0,
                        help="uniform identity floor, all sources (default 90)")
    parser.add_argument("--min-coverage", type=float, default=90.0,
                        help="uniform coverage floor, all sources (default 90). "
                             "PlasmidFinder's own default is 60, which is what reports "
                             "IncQ1 at 66.5%% coverage in 153 genomes.")
    parser.add_argument("--assemblies", default=Path("data/assemblies"), type=Path,
                        help="needed for contig lengths, to tell a truncated gene from a "
                             "partial match")
    parser.add_argument("--edge-bp", type=int, default=50,
                        help="a hit within this many bases of a contig end is treated as "
                             "truncated, so its low coverage is forgiven (default 50; "
                             "measured, sul2's partials sit at 1-2 bp and IncQ1's at "
                             "103-106, so the gap is wide)")
    parser.add_argument("--max-contigs", type=int, default=150,
                        help="assembly QC: exclude above this many contigs (default 150)")
    parser.add_argument("--intrinsic-prevalence", type=float, default=0.99,
                        help="a gene in at least this fraction of genomes, and not called "
                             "acquired by AMRFinderPlus, is treated as intrinsic")
    parser.add_argument("--keep-qc-fail", action="store_true",
                        help="keep genomes that fail assembly QC (they stay flagged)")
    parser.add_argument("--no-collapse-allele-letters", action="store_true",
                        help="do not treat blaTEM-1B as blaTEM-1")
    args = parser.parse_args()

    if not args.sheet.exists():
        sys.exit(f"{args.sheet} not found. Run 01_select_genomes.py first.")
    rows = list(csv.DictReader(args.sheet.open(), delimiter="\t"))
    args.outdir.mkdir(parents=True, exist_ok=True)

    # ---- metadata and assembly QC ------------------------------------------------------
    metadata = []
    for row in rows:
        contigs = int(row["contigs"]) if row["contigs"].strip().isdigit() else None
        observed = (args.resdir / "plasmidfinder" / row["sample"] / "results_tab.tsv")
        entry = dict(row)
        entry["has_results"] = observed.exists()
        entry["qc_pass"] = True
        entry["qc_reason"] = ""
        metadata.append(entry)

    # Contig counts come from the assemblies actually analysed, not the consortium's
    # figures, because the QC rule is about the genomes these calls were made on.
    observed_contigs = {}
    index_path = args.resdir / "assembly_index.tsv"
    counts_path = args.resdir / "contig_counts.tsv"
    if counts_path.exists():
        for row in csv.DictReader(counts_path.open(), delimiter="\t"):
            observed_contigs[row["sample"]] = int(row["contigs"])
    else:
        # Derived from the assemblies once and cached, so 05 and 06 agree with 04.
        import gzip
        for entry in metadata:
            path = Path("data/assemblies") / f"{entry['sample']}.fasta.gz"
            if not path.exists():
                continue
            try:
                with gzip.open(path, "rt") as handle:
                    observed_contigs[entry["sample"]] = sum(
                        1 for line in handle if line.startswith(">"))
            except OSError:
                continue
        if observed_contigs:
            with counts_path.open("w", newline="") as handle:
                writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
                writer.writerow(["sample", "contigs"])
                for sample in sorted(observed_contigs):
                    writer.writerow([sample, observed_contigs[sample]])

    for entry in metadata:
        contigs = observed_contigs.get(entry["sample"])
        entry["contigs_observed"] = contigs if contigs is not None else ""
        if not entry["has_results"]:
            entry["qc_pass"], entry["qc_reason"] = False, "no tool results"
        elif contigs is not None and contigs > args.max_contigs:
            entry["qc_pass"] = False
            entry["qc_reason"] = f"{contigs} contigs > {args.max_contigs}"

    failed = [e for e in metadata if not e["qc_pass"]]
    samples = [e["sample"] for e in metadata
               if e["qc_pass"] or (args.keep_qc_fail and e["has_results"])]

    print(f"{len(metadata)} genomes in {args.sheet}")
    if failed:
        print(f"  {len(failed)} fail QC:")
        for entry in failed:
            print(f"    {entry['sample']:<14} {entry['group']:<8} {entry['qc_reason']}")
        print(f"  {'kept anyway (--keep-qc-fail)' if args.keep_qc_fail else 'excluded'}")
    print(f"  {len(samples)} genomes carried into the matrices")
    groups = collections.Counter(e["group"] for e in metadata if e["sample"] in samples)
    print(f"  {dict(groups)}\n")

    # ---- read every source -------------------------------------------------------------
    records, screened = [], []
    for sample in samples:
        records.extend(read_amrfinder(args.resdir, sample))
        records.extend(read_abricate(args.resdir, sample, "card", "card", "acquired"))
        records.extend(read_abricate(args.resdir, sample, "resfinder", "resfinder",
                                     "acquired"))
        records.extend(read_abricate(args.resdir, sample, "plasmidfinder",
                                     "abricate_plasmidfinder", "replicon"))
        records.extend(read_plasmidfinder(args.resdir, sample))
        screened.extend(read_mutations_screened(args.resdir, sample))

    if not records:
        sys.exit("no tool output found; run 03_run_amr_tools.py first")

    frame = pd.DataFrame.from_records(records)
    frame["feature"] = [normalise(n, not args.no_collapse_allele_letters)
                        for n in frame["raw_name"]]

    # How far each hit sits from the nearer end of its contig. A gene that runs off the
    # end is truncated by the assembly, not by biology, and a low coverage there says
    # nothing about whether the gene is present. See the docstring for the measurements.
    lengths = {sample: contig_lengths(sample, args.assemblies) for sample in samples}
    edges = []
    for sample, contig, start, end in zip(frame["sample"], frame["contig"],
                                          frame["hit_start"], frame["hit_end"]):
        length = lengths.get(sample, {}).get(contig)
        if not length or pd.isna(start) or pd.isna(end):
            edges.append(None)
            continue
        low, high = sorted((int(start), int(end)))
        edges.append(max(0, min(low - 1, length - high)))
    frame["bp_to_contig_edge"] = edges
    frame["runs_off_contig"] = [e is not None and e <= args.edge_bp for e in edges]

    # A missing identity or coverage is not a failure: AMRFinderPlus reports point
    # mutations by a method that does not always populate both. Only a value that is
    # present and below the floor fails. Coverage is additionally forgiven where the hit
    # runs off the contig end.
    frame["passes"] = [
        (identity is None or pd.isna(identity) or identity >= args.min_identity)
        and (coverage is None or pd.isna(coverage) or coverage >= args.min_coverage
             or truncated)
        for identity, coverage, truncated in zip(frame["identity"], frame["coverage"],
                                                 frame["runs_off_contig"])]

    rescued = frame[(frame["coverage"] < args.min_coverage) & frame["runs_off_contig"]]
    if len(rescued):
        print(f"\n{len(rescued)} call(s) below {args.min_coverage:.0f}% coverage kept "
              f"because the hit runs off a contig end:")
        for feature, group in rescued.groupby("feature"):
            edge = group["bp_to_contig_edge"].max()
            print(f"  {feature:<18}{len(group):>4} call(s), "
                  f"coverage {group['coverage'].min():.1f}-{group['coverage'].max():.1f}%, "
                  f"within {int(edge)} bp of a contig end")
        print("  a plain coverage floor would have discarded these as partial junk")

        # AMRFinderPlus labels contig-end truncation itself, as method
        # PARTIAL_CONTIG_END. It is the only one of these tools that does, so it serves as
        # an independent check on the rule above rather than as its source: the rule has to
        # work for ABRicate and PlasmidFinder too, which say nothing about contig ends.
        # Compared only among calls whose coverage is actually short. `runs_off_contig` is
        # purely positional and fires on any hit that happens to lie near a contig end,
        # including full-coverage ones it never needs to rescue; AMRFinderPlus applies its
        # label only where the gene is both partial and truncated. Comparing the raw flags
        # would show a large false disagreement.
        short = frame["coverage"] < args.min_coverage
        from_amrfinder = frame["source"] == "amrfinder"
        mine = frame["runs_off_contig"] & short & from_amrfinder
        theirs = (frame["method"].fillna("").str.contains("PARTIAL_CONTIG_END")
                  & short & from_amrfinder)
        if theirs.any():
            print(f"  cross-check: AMRFinderPlus itself flags {int(theirs.sum())} call(s) "
                  f"PARTIAL_CONTIG_END; this rule flags {int(mine.sum())}, "
                  f"agreeing on {int((mine & theirs).sum())}")
            if int((mine ^ theirs).sum()):
                print(f"  {int((mine ^ theirs).sum())} disagree, so --edge-bp may need "
                      f"adjusting; see calls_long.tsv")

    print(f"{len(frame):,} calls read from {frame['source'].nunique()} sources")
    for source, group in frame.groupby("source"):
        kept = int(group["passes"].sum())
        print(f"  {source:<24}{len(group):>7} calls, {kept:>7} pass "
              f"id>={args.min_identity:.0f} cov>={args.min_coverage:.0f}")

    # ---- intrinsic vs acquired ---------------------------------------------------------
    intrinsic, evidence, gap = derive_intrinsic(frame, len(samples),
                                                args.intrinsic_prevalence)
    frame.loc[frame["feature"].isin(intrinsic)
              & (frame["feature_class"] == "acquired"), "feature_class"] = "intrinsic"

    print(f"\n{len(intrinsic)} gene(s) classified intrinsic "
          f"(>= {args.intrinsic_prevalence:.0%} of genomes, not acquired per AMRFinderPlus)")
    if gap[0] is not None and gap[1] is not None:
        print(f"  the cut sits in a gap: lowest intrinsic {gap[0]}/{len(samples)} genomes, "
              f"highest acquired {gap[1]}/{len(samples)}")
        if gap[1] >= gap[0]:
            print("  WARNING: no gap. The prevalence rule is not safe on this data; "
                  "inspect intrinsic_genes.tsv before trusting 05.")
    print(f"  {', '.join(sorted(intrinsic)[:8])}{' ...' if len(intrinsic) > 8 else ''}")

    # ---- names that could not be reconciled --------------------------------------------
    # A gene seen by only one source is either a real difference in catalogue scope or a
    # name this script failed to match. They are indistinguishable from the matrix alone,
    # so every one is listed for a human to judge.
    #
    # A source counts as having seen a feature if it reported it under ANY class. That
    # matters: AMRFinderPlus types `qacEdelta1` STRESS/BIOCIDE while CARD types it as a
    # resistance gene, and comparing only within a class would report AMRFinderPlus as
    # having missed a gene it found in 192 genomes. The class each source assigned is
    # recorded instead, so a classification difference reads as one.
    # Intrinsic genes are deliberately absent: CARD cataloguing `acrB` while AMRFinderPlus
    # does not is the scope difference this script already identified and labelled, so
    # listing all 20 again here would bury the mismatches that are not yet explained.
    comparable = {"acquired": {"amrfinder", "card", "resfinder"},
                  "replicon": {"plasmidfinder", "abricate_plasmidfinder"}}
    relevant = frame[frame["feature_class"] != "point"]
    reconciliation = []
    for feature, group in relevant.groupby("feature"):
        seen = set(group["source"])
        expected = set().union(*(comparable.get(c, set())
                                 for c in set(group["feature_class"])))
        classes = sorted({f"{s}:{c}" for s, c in zip(group["source"],
                                                     group["feature_class"])})
        reconciliation.append({
            "feature": feature,
            "raw_names": "; ".join(sorted(set(group["raw_name"]))),
            "classified_by_source": "; ".join(classes),
            "found_by": ",".join(sorted(seen)),
            "missing_from": ",".join(sorted(expected - seen)),
            "genomes": int(group["sample"].nunique()),
        })
    unmatched = [r for r in reconciliation if r["missing_from"]]
    print(f"\n{len(unmatched)} feature(s) not seen by every applicable source")
    print("  each is a catalogue-scope difference OR a name this script failed to match;")
    print("  the matrix cannot tell them apart, so check name_reconciliation.tsv")
    for row in sorted(unmatched, key=lambda r: -r["genomes"])[:8]:
        print(f"    {row['feature']:<22}{row['genomes']:>4} genomes  "
              f"missing from {row['missing_from']:<22} [{row['classified_by_source']}]")

    # ---- write -------------------------------------------------------------------------
    def write(name, table, index=False):
        path = args.outdir / name
        table.to_csv(path, sep="\t", index=index)
        return path

    written = []
    metadata_frame = pd.DataFrame(metadata)
    metadata_frame["in_matrix"] = metadata_frame["sample"].isin(samples)
    written.append(write("metadata.tsv", metadata_frame))
    written.append(write("calls_long.tsv", frame))
    written.append(write("intrinsic_genes.tsv", pd.DataFrame(evidence)))
    written.append(write("name_reconciliation.tsv",
                         pd.DataFrame(reconciliation).sort_values("feature")))
    if screened:
        written.append(write("mutations_screened.tsv", pd.DataFrame(screened)))

    plan = [
        ("acquired", "amrfinder"), ("acquired", "card"), ("acquired", "resfinder"),
        ("point", "amrfinder"), ("stress", "amrfinder"),
        ("replicon", "plasmidfinder"), ("replicon", "abricate_plasmidfinder"),
    ]
    print()
    for feature_class, source in plan:
        for strict, tag in ((True, "strict"), (False, "raw")):
            table = presence_matrix(frame, samples, source, feature_class, strict)
            name = f"matrix_{feature_class}_{source}_{tag}.tsv"
            written.append(write(name, table, index=True))
        strict_table = presence_matrix(frame, samples, source, feature_class, True)
        raw_table = presence_matrix(frame, samples, source, feature_class, False)
        if raw_table.shape[1]:
            print(f"  {feature_class:<10}{source:<24}"
                  f"{strict_table.shape[1]:>3} features strict, "
                  f"{raw_table.shape[1]:>3} raw")

    manifest = {
        "genomes_in_matrices": len(samples),
        "qc_excluded": [{"sample": e["sample"], "reason": e["qc_reason"]}
                        for e in failed],
        "thresholds": {"min_identity": args.min_identity,
                       "min_coverage": args.min_coverage,
                       "max_contigs": args.max_contigs,
                       "intrinsic_prevalence": args.intrinsic_prevalence},
        "intrinsic_genes": sorted(intrinsic),
        "prevalence_gap": {"lowest_intrinsic": gap[0], "highest_acquired": gap[1]},
        "unreconciled_features": len(unmatched),
        "note": ("`strict` matrices apply the uniform identity and coverage floors; `raw` "
                 "applies each tool's own defaults. Compare the two to separate a real "
                 "disagreement from a threshold artefact, e.g. IncQ1."),
    }
    (args.outdir / "matrix_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")

    print(f"\nWrote {len(written) + 1} files to {args.outdir}")
    print("Next: 05_compare_calls.py")


if __name__ == "__main__":
    main()
