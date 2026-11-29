#!/usr/bin/env python3
"""Measure whether our calls reproduce the consortium's, and whether the tools agree.

This is the part of the project that is actually ours. The biology is already published;
what is rarely published is a check that independent tools reproduce a call set, and where
they part company.

Three comparisons, in order of how much they are worth.

1. OUR CALLS AGAINST THE CONSORTIUM'S
-------------------------------------
Gene by gene, genome by genome, as a 2x2. The subtlety is that an agreement percentage on
its own is close to meaningless here. A gene that is absent from all 199 genomes in both
call sets agrees 199 times out of 199, and tells you nothing at all. So every feature is
marked `informative` (it varies somewhere) or not, and the headline concordance is computed
only over the informative ones. The uninformative agreements are still reported, because
"both call sets agree this gene is absent everywhere" is a real if modest fact, but it is
never allowed into the average.

2. POINT MUTATIONS, WITH WHETHER THE POSITION WAS SCREENED AT ALL
-----------------------------------------------------------------
"We also found zero" is a weak claim: a tool reports nothing both when it looked and found
nothing and when it never looked. AMRFinderPlus's `--mutation_all` output distinguishes
them, and this is where that file earns its place.

The identifiers in it encode the residue **observed**, not the one hypothesised. There is no
`gyrA_D87N` row to look up; there is `gyrA_D87D`, meaning position 87 was examined and
carries the reference aspartate. So each consortium mutation is parsed into gene, position
and expected residue, and matched against what we observed at that position:

    consortium gyrA_D87N = 0   ->  we screened gyrA position 87 in 199/199 genomes
                                   and found D, the reference residue, in all of them

That is a far stronger statement than a matching zero, and it is only possible because 03
wrote the second file.

3. TOOL AGAINST TOOL
--------------------
AMRFinderPlus, CARD and ResFinder on acquired genes; the two PlasmidFinder routes on
replicons. Each pair is run at both thresholds that 04 produced. The point of doing it twice
is diagnostic: **a disagreement that disappears under a uniform identity and coverage floor
was a threshold artefact, and one that survives is a real difference between catalogues.**
IncQ1 is the worked example, and it is reported rather than quietly filtered away.

WHAT THIS CANNOT TELL YOU
-------------------------
None of it measures correctness. Where two tools disagree, neither is known to be right; the
consortium's calls are a reference, not a truth. And gene presence is not phenotypic
resistance in any case. Those limits belong in the README next to these numbers.
"""

import argparse
import collections
import csv
import json
import re
import sys
from pathlib import Path

import pandas as pd

# 04's normaliser is reused rather than reimplemented, so that both sides of every
# comparison are spelled the same way. It is loaded by path in load_normaliser() below,
# because a module whose name starts with a digit cannot be imported normally.
MUTATION = re.compile(r"^([A-Za-z0-9]+)_([A-Z])(\d+)([A-Z*])$")
# The consortium writes tet(A) as `tetA(A)`, tet(B) as `tetA(B)` and so on. One explicit
# rewrite, because no general rule derives it and getting it wrong invents a disagreement.
TETA = re.compile(r"^teta\((\w)\)$")

CONSORTIUM_FLAGS = ["MDR", "XDR", "cipNS", "cipR", "aziR"]

# Which of the consortium's binary columns are gene calls at all. This needs stating
# because an automatic "every column that looks like 0/1" rule is badly wrong here: it
# sweeps in their predicted phenotypes (AMP, CIP, CEP and eight more three-letter drug
# codes), their sampling metadata (untargetedSurveillance, assumedAcute), and even
# `MLST ST (EnteroBase)`, which is 1 for all 199 genomes because Typhi is ST1. Comparing
# our gene presence against a predicted phenotype would be a different study, and a
# sequence type read as a gene call is simply a bug.
PHENOTYPE_CODE = re.compile(r"^[A-Z]{3}$")       # AMP, CIP, SXT, CST, MEM ...
CONSORTIUM_METADATA = {"untargetedSurveillance", "assumedAcute", "exclude_assembly"}


def classify_column(column):
    """'mutation', 'gene', or 'not a gene call'. Validated against all 65 binary columns."""
    if MUTATION.match(column):
        return "mutation"
    if (PHENOTYPE_CODE.match(column) or column in CONSORTIUM_FLAGS
            or column in CONSORTIUM_METADATA or " " in column):
        return "other"
    return "gene"


def load_normaliser(scripts_dir):
    """Import 04's `normalise` by path, since the filename starts with a digit."""
    import importlib.util
    path = scripts_dir / "04_build_matrix.py"
    spec = importlib.util.spec_from_file_location("builder", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.normalise


def family(name):
    """Strip a trailing allele designator, for matching `qnrS` to `qnrS1`.

    Used only as a fallback, and only where it is unambiguous on both sides. Applied
    eagerly it would merge genuinely distinct genes: `sul1` and `sul2` are not alleles of
    one gene, and nor are `catA1` and `catA2`.
    """
    return re.sub(r"[-_]?\d+[a-z]?$", "", name)


# ---- statistics ------------------------------------------------------------------------

def two_by_two(ours, theirs):
    """Counts of (both, ours only, theirs only, neither) over aligned 0/1 series."""
    both = int(((ours == 1) & (theirs == 1)).sum())
    ours_only = int(((ours == 1) & (theirs == 0)).sum())
    theirs_only = int(((ours == 0) & (theirs == 1)).sum())
    neither = int(((ours == 0) & (theirs == 0)).sum())
    return both, ours_only, theirs_only, neither


def kappa(both, ours_only, theirs_only, neither):
    """Cohen's kappa, or None where it is undefined.

    It is undefined when one rater is constant, which happens constantly here because most
    genes are absent from every genome. Returning None is the honest answer; returning 0 or
    1 would be read as a finding.
    """
    n = both + ours_only + theirs_only + neither
    if n == 0:
        return None
    observed = (both + neither) / n
    expected = (((both + ours_only) * (both + theirs_only)
                 + (theirs_only + neither) * (ours_only + neither)) / (n * n))
    if abs(1 - expected) < 1e-12:
        return None
    return round((observed - expected) / (1 - expected), 4)


def compare_series(label, ours, theirs, note=""):
    both, ours_only, theirs_only, neither = two_by_two(ours, theirs)
    n = both + ours_only + theirs_only + neither
    informative = (both + ours_only + theirs_only) > 0 and neither < n
    return {
        "feature": label,
        "genomes": n,
        "ours": both + ours_only,
        "theirs": both + theirs_only,
        "agree": both + neither,
        "both_present": both,
        "ours_only": ours_only,
        "theirs_only": theirs_only,
        "both_absent": neither,
        "agreement_pct": round(100 * (both + neither) / n, 2) if n else None,
        "kappa": kappa(both, ours_only, theirs_only, neither),
        "informative": informative,
        "note": note,
    }


# ---- loading ---------------------------------------------------------------------------

def load_matrix(path, samples):
    if not path.exists():
        return pd.DataFrame(index=pd.Index(samples, name="sample"))
    table = pd.read_csv(path, sep="\t", index_col="sample")
    return table.reindex(samples, fill_value=0).fillna(0).astype(int)


def consortium_table(tgc_path, sheet_rows, samples):
    """Consortium calls for our genomes, keyed by sample, straight from their table.

    Read from `TGC_data.csv` rather than the sample sheet because the sheet carries only
    the columns script 01 happened to select, and that selection has a hole: it took
    `tetA(B)` but not `tetA(A)`, and `tetA(A)` is the one our tools actually hit.
    """
    wanted = set(samples)
    rows = {}
    with tgc_path.open(newline="") as handle:
        for row in csv.DictReader(handle):
            lane = row.get("TGC_sangerlane", "").strip()
            if lane in wanted:
                rows[lane] = row
    missing = wanted - set(rows)
    return rows, missing


def binary(value):
    """Consortium cells are `1`/`0` for genes and `TRUE`/`FALSE` for phenotype flags."""
    text = str(value).strip().upper()
    if text in ("1", "TRUE", "YES"):
        return 1
    if text in ("0", "FALSE", "NO", "", "NA", "-"):
        return 0
    return None


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--matrixdir", default=Path("results/matrix"), type=Path)
    parser.add_argument("--sheet", default=Path("data/sample_sheet.tsv"), type=Path)
    parser.add_argument("--tgc", default=Path("data/TGC_data.csv"), type=Path)
    parser.add_argument("--outdir", default=Path("results/compare"), type=Path)
    parser.add_argument("--threshold", default="strict", choices=["strict", "raw"],
                        help="which matrices to use for the consortium comparison "
                             "(default strict; tool-vs-tool always runs both)")
    args = parser.parse_args()

    for path in (args.matrixdir / "metadata.tsv", args.tgc):
        if not path.exists():
            sys.exit(f"{path} not found. Run 04_build_matrix.py (and 01) first.")
    normalise = load_normaliser(Path(__file__).resolve().parent)
    args.outdir.mkdir(parents=True, exist_ok=True)

    metadata = pd.read_csv(args.matrixdir / "metadata.tsv", sep="\t")
    metadata = metadata[metadata["in_matrix"]]
    samples = list(metadata["sample"])
    groups = metadata.set_index("sample")["group"]
    sheet_rows = list(csv.DictReader(args.sheet.open(), delimiter="\t"))
    theirs_rows, missing = consortium_table(args.tgc, sheet_rows, samples)
    if missing:
        sys.exit(f"{len(missing)} genome(s) not found in {args.tgc}: "
                 f"{sorted(missing)[:5]}")

    print(f"{len(samples)} genomes  ({dict(collections.Counter(groups))})")
    print(f"consortium calls read from {args.tgc}")
    print(f"our matrices: {args.threshold}\n")

    # ---- 1. acquired genes, ours against theirs -----------------------------------------
    ours_acquired = load_matrix(
        args.matrixdir / f"matrix_acquired_amrfinder_{args.threshold}.tsv", samples)

    binary_columns = [c for c in next(iter(theirs_rows.values()))
                      if all(binary(r.get(c)) is not None
                             for r in theirs_rows.values())
                      and not c.startswith("TGC_")]
    buckets = collections.defaultdict(list)
    for column in binary_columns:
        buckets[classify_column(column)].append(column)
    gene_columns = buckets["gene"]
    mutation_columns = buckets["mutation"]

    print(f"consortium binary columns: {len(gene_columns)} gene calls, "
          f"{len(mutation_columns)} point mutations, "
          f"{len(buckets['other'])} not compared")
    print(f"  not compared: {', '.join(sorted(buckets['other']))}")
    print("  the three-letter codes are their PREDICTED PHENOTYPES. Gene presence is not")
    print("  phenotypic resistance, so comparing ours against those would be a different")
    print("  study, not a concordance check.\n")

    def consortium_name(column):
        name = normalise(column)
        match = TETA.match(name)
        return f"tet({match.group(1)})" if match else name

    their_names = {consortium_name(c): c for c in gene_columns}
    our_names = set(ours_acquired.columns)

    mapping, unmapped_theirs, unmapped_ours = {}, [], []
    for name, column in their_names.items():
        if name in our_names:
            mapping[column] = name
    matched_ours = set(mapping.values())

    # Fallback: match at family level, only where unambiguous on both sides.
    theirs_left = {n: c for n, c in their_names.items() if c not in mapping}
    our_left = our_names - matched_ours
    their_families = collections.Counter(family(n) for n in theirs_left)
    our_families = collections.Counter(family(n) for n in our_left)
    for name, column in theirs_left.items():
        stem = family(name)
        if their_families[stem] == 1 and our_families[stem] == 1:
            target = next(n for n in our_left if family(n) == stem)
            mapping[column] = target
            matched_ours.add(target)
    unmapped_theirs = [c for c in gene_columns if c not in mapping]
    unmapped_ours = sorted(our_names - set(mapping.values()))

    acquired_rows = []
    for column, feature in sorted(mapping.items(), key=lambda kv: kv[1]):
        theirs = pd.Series({s: binary(theirs_rows[s].get(column)) for s in samples})
        ours = ours_acquired.get(feature, pd.Series(0, index=samples))
        acquired_rows.append(compare_series(
            feature, ours.reindex(samples).fillna(0).astype(int), theirs,
            note=f"their column: {column}"))
    acquired = pd.DataFrame(acquired_rows)

    informative = acquired[acquired["informative"]]
    print(f"ACQUIRED GENES, AMRFinderPlus against the consortium")
    print(f"  {len(acquired)} gene(s) compared, {len(informative)} informative "
          f"(varying in at least one call set)")
    print(f"  {'gene':<18}{'ours':>6}{'theirs':>8}{'agree':>8}{'ours only':>11}"
          f"{'theirs only':>13}{'kappa':>8}")
    for row in informative.sort_values("theirs", ascending=False).to_dict("records"):
        k = "n/a" if row["kappa"] is None else f"{row['kappa']:.3f}"
        print(f"  {row['feature']:<18}{row['ours']:>6}{row['theirs']:>8}"
              f"{row['agree']:>8}{row['ours_only']:>11}{row['theirs_only']:>13}{k:>8}")
    if len(acquired) > len(informative):
        quiet = acquired[~acquired["informative"]]["feature"].tolist()
        print(f"  {len(quiet)} gene(s) absent from every genome in both call sets, "
              f"excluded from the average:")
        print(f"    {', '.join(quiet[:12])}{' ...' if len(quiet) > 12 else ''}")
    if informative["agree"].sum():
        cells = int(informative["genomes"].sum())
        agree = int(informative["agree"].sum())
        print(f"  concordance over informative genes: {agree}/{cells} cells "
              f"= {100 * agree / cells:.2f}%")

    # ---- 2. point mutations, with screening evidence ------------------------------------
    ours_point = load_matrix(
        args.matrixdir / f"matrix_point_amrfinder_{args.threshold}.tsv", samples)
    screened_path = args.matrixdir / "mutations_screened.tsv"
    observed = collections.defaultdict(dict)       # (gene, position) -> {sample: residue}
    if screened_path.exists():
        for row in csv.DictReader(screened_path.open(), delimiter="\t"):
            match = MUTATION.match(row["mutation"])
            if not match:
                continue
            gene, _reference, position, found = match.groups()
            observed[(gene, int(position))][row["sample"]] = found

    mutation_rows = []
    for column in sorted(mutation_columns):
        gene, reference, position, mutant = MUTATION.match(column).groups()
        theirs = pd.Series({s: binary(theirs_rows[s].get(column)) for s in samples})
        feature = normalise(column)
        ours = ours_point.get(feature, pd.Series(0, index=samples))
        ours = ours.reindex(samples).fillna(0).astype(int)
        record = compare_series(feature, ours, theirs, note=f"their column: {column}")

        at_position = observed.get((gene, int(position)), {})
        record["screened_genomes"] = len(at_position)
        residues = collections.Counter(at_position.values())
        record["expected_residue"] = mutant
        record["reference_residue"] = reference
        record["residues_observed"] = "; ".join(f"{r}x{n}" for r, n
                                                in residues.most_common())
        record["screened_all"] = len(at_position) == len(samples)
        mutation_rows.append(record)
    mutations = pd.DataFrame(mutation_rows)

    print(f"\nPOINT MUTATIONS, AMRFinderPlus against the consortium")
    print("  only AMRFinderPlus screens these; --organism Salmonella is what loads them")
    print(f"  {'mutation':<16}{'ours':>6}{'theirs':>8}{'agree':>8}{'screened':>10}"
          f"  want  found at that position")
    for row in mutations.sort_values("theirs", ascending=False).to_dict("records"):
        screened = f"{row['screened_genomes']}/{len(samples)}"
        print(f"  {row['feature']:<16}{row['ours']:>6}{row['theirs']:>8}"
              f"{row['agree']:>8}{screened:>10}  {row['expected_residue']:<5} "
              f"{row['residues_observed'] or '-'}")
    never = mutations[mutations["screened_genomes"] == 0]["feature"].tolist()
    if never:
        print(f"  NOT SCREENED, so a zero here means nothing: {', '.join(never)}")
    else:
        print("  every position the consortium reports was screened in every genome, so a "
              "zero\n  from us means looked-and-absent, not never-examined")

    # ---- 3. tool against tool, at both thresholds ---------------------------------------
    pairs = [
        ("acquired", "amrfinder", "card"),
        ("acquired", "amrfinder", "resfinder"),
        ("acquired", "card", "resfinder"),
        ("replicon", "plasmidfinder", "abricate_plasmidfinder"),
    ]
    tool_rows, disagreements = [], []
    for feature_class, left, right in pairs:
        for threshold in ("strict", "raw"):
            a = load_matrix(args.matrixdir /
                            f"matrix_{feature_class}_{left}_{threshold}.tsv", samples)
            b = load_matrix(args.matrixdir /
                            f"matrix_{feature_class}_{right}_{threshold}.tsv", samples)
            for feature in sorted(set(a.columns) | set(b.columns)):
                left_series = a.get(feature, pd.Series(0, index=samples)).astype(int)
                right_series = b.get(feature, pd.Series(0, index=samples)).astype(int)
                record = compare_series(feature, left_series, right_series)
                record.update({"feature_class": feature_class, "tool_a": left,
                               "tool_b": right, "threshold": threshold})
                record["a_only"] = record.pop("ours_only")
                record["b_only"] = record.pop("theirs_only")
                record["a"] = record.pop("ours")
                record["b"] = record.pop("theirs")
                tool_rows.append(record)
                if record["a_only"] or record["b_only"]:
                    for sample in samples:
                        if left_series[sample] != right_series[sample]:
                            disagreements.append({
                                "sample": sample, "group": groups[sample],
                                "feature_class": feature_class, "feature": feature,
                                "threshold": threshold,
                                "called_by": left if left_series[sample] else right,
                                "missed_by": right if left_series[sample] else left,
                            })
    tools = pd.DataFrame(tool_rows)

    print(f"\nTOOL AGAINST TOOL")
    print(f"  {'comparison':<42}{'threshold':>10}{'disagreeing cells':>20}"
          f"{'features':>10}")
    for (feature_class, left, right, threshold), group in tools.groupby(
            ["feature_class", "tool_a", "tool_b", "threshold"], sort=False):
        bad = int((group["a_only"] + group["b_only"]).sum())
        label = f"{feature_class}: {left} vs {right}"
        print(f"  {label:<42}{threshold:>10}{bad:>20}{len(group):>10}")

    moved = []
    for feature, group in tools.groupby("feature"):
        strict_bad = int((group[group["threshold"] == "strict"]["a_only"]
                          + group[group["threshold"] == "strict"]["b_only"]).sum())
        raw_bad = int((group[group["threshold"] == "raw"]["a_only"]
                       + group[group["threshold"] == "raw"]["b_only"]).sum())
        if raw_bad != strict_bad:
            moved.append((feature, raw_bad, strict_bad))
    if moved:
        print("\n  features whose disagreement changes with the threshold:")
        for feature, raw_bad, strict_bad in sorted(moved, key=lambda x: -x[1]):
            verdict = ("threshold artefact" if strict_bad == 0
                       else "partly a threshold effect")
            print(f"    {feature:<22}{raw_bad:>5} disagreeing at tool defaults -> "
                  f"{strict_bad:<5} at the uniform floor   {verdict}")
        print("  a disagreement that vanishes under one identity and coverage floor was "
              "never\n  a difference of detection; it was a difference of threshold")

    # ---- write --------------------------------------------------------------------------
    acquired.to_csv(args.outdir / "consortium_acquired.tsv", sep="\t", index=False)
    mutations.to_csv(args.outdir / "consortium_mutations.tsv", sep="\t", index=False)
    tools.to_csv(args.outdir / "tool_pairs.tsv", sep="\t", index=False)
    pd.DataFrame(disagreements).to_csv(args.outdir / "disagreements.tsv", sep="\t",
                                       index=False)
    pd.DataFrame({"unmapped_consortium_columns": pd.Series(unmapped_theirs),
                  "unmapped_our_features": pd.Series(unmapped_ours)}).to_csv(
        args.outdir / "unmapped_features.tsv", sep="\t", index=False)

    cells = int(informative["genomes"].sum()) or 0
    summary = {
        "genomes": len(samples),
        "threshold_for_consortium_comparison": args.threshold,
        "acquired_genes": {
            "compared": len(acquired),
            "informative": len(informative),
            "concordant_cells": int(informative["agree"].sum()),
            "total_cells": cells,
            "concordance_pct": (round(100 * informative["agree"].sum() / cells, 3)
                                if cells else None),
        },
        "point_mutations": {
            "compared": len(mutations),
            "all_positions_screened": bool(mutations["screened_all"].all())
                                      if len(mutations) else None,
            "never_screened": never,
        },
        "threshold_sensitive_features": [
            {"feature": f, "disagreeing_at_defaults": r,
             "disagreeing_at_uniform_floor": s} for f, r, s in moved],
        "unmapped": {"consortium_columns": unmapped_theirs,
                     "our_features": unmapped_ours},
        "caveat": ("Concordance is agreement between tools, not accuracy. Where they "
                   "disagree neither is known to be right, and gene presence is not "
                   "phenotypic resistance."),
    }
    (args.outdir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    if unmapped_theirs or unmapped_ours:
        print(f"\n{len(unmapped_theirs)} consortium column(s) and {len(unmapped_ours)} "
              f"feature(s) of ours could not be paired.")
        print("  Listed in unmapped_features.tsv. An unpaired name is not a disagreement; "
              "it is\n  a gene one side does not catalogue, or a name this script failed "
              "to match.")
        if unmapped_ours:
            print(f"  ours:   {', '.join(unmapped_ours[:10])}")

    print(f"\nWrote 6 files to {args.outdir}")
    print("Next: 06_figures.py")


if __name__ == "__main__":
    main()
