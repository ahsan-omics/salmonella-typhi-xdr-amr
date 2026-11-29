#!/usr/bin/env python3
"""Choose the 200 genomes this project analyses, and write the sample sheet.

The comparison is between XDR and non-XDR Pakistani isolates from the same years. Both
groups get filtered the same way and then matched on year, so that resistance is the only
thing that differs between them.

Why each filter exists:

  Pakistan, 2016-2018   the XDR outbreak window. An earlier plan compared across time
                        instead, which cannot work: Pakistan has 34 genomes from 2003,
                        one from 2015, then nothing until 2017. The transition years are
                        absent from the archive, so any step drawn at 2016 would show
                        when people sequenced rather than when the biology changed.

  untargeted only       86 of the XDR genomes come from targeted AMR investigation,
                        meaning somebody sequenced them because they looked resistant.
                        Keeping them would build a selection effect into the cases that
                        the controls do not share.

  4.3.1.1 as control    the direct parent lineage of the XDR genotype 4.3.1.1.P1.
                        Comparing a strain against its own parent means the plasmid is
                        genuinely what differs, rather than one of several things.

  year-matched          available cases are 73% from 2018, controls 56% from 2017.
                        Sampling blind would leave the groups differing in year as well
                        as in resistance, and nothing downstream could separate the two.

The consortium's own AMR calls are carried into the sample sheet unchanged. They are not
used to choose anything; they are the reference that 05_compare_calls.py measures our own
tool output against.
"""

import argparse
import collections
import csv
import random
import sys
import urllib.request
from pathlib import Path

TGC_URL = ("https://raw.githubusercontent.com/typhoidgenomics/"
           "TyphoidGenomicsConsortiumWG1/main/TGC_data.csv")

# Carried through to the sample sheet so 05 can compare our calls against theirs.
CONSORTIUM_CALLS = [
    "MDR", "XDR", "cipNS", "cipR", "aziR",
    "blaCTX-M-15_23", "qnrS", "catA1", "dfrA7", "sul1", "sul2", "tetA(B)",
    "gyrA_S83F", "gyrA_S83Y", "gyrA_D87N", "gyrA_D87G", "parC_S80I",
    "acrB_R717L", "acrB_R717Q",
    "Inc Types",
]


def truthy(value):
    return str(value).strip().lower() in ("true", "1", "yes")


def fetch_table(path, refresh):
    """Cache the consortium table locally; it is 8 MB and does not change often."""
    if path.exists() and not refresh:
        print(f"Using cached {path} ({path.stat().st_size / 1e6:.1f} MB)")
    else:
        print(f"Downloading {TGC_URL}")
        path.parent.mkdir(parents=True, exist_ok=True)
        request = urllib.request.Request(path.name and TGC_URL,
                                         headers={"User-Agent": "typhi-amr-calls"})
        with urllib.request.urlopen(request, timeout=300) as response:
            path.write_bytes(response.read())
        print(f"  saved {path} ({path.stat().st_size / 1e6:.1f} MB)")
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def year_matched_plan(cases, controls, target):
    """Pick how many to take from each year so both groups get the same distribution.

    Each year can supply at most min(cases, controls) matched pairs. Those caps are then
    filled in proportion to what is available, which keeps the shape of the real year
    distribution instead of flattening it.
    """
    case_years = collections.Counter(r["Year"].strip() for r in cases)
    control_years = collections.Counter(r["Year"].strip() for r in controls)
    caps = {y: min(case_years[y], control_years[y])
            for y in set(case_years) | set(control_years)}
    caps = {y: n for y, n in caps.items() if n > 0}

    total_available = sum(caps.values())
    if total_available < target:
        print(f"  note: only {total_available} year-matched pairs are possible, "
              f"below the requested {target}")
        return dict(caps), total_available

    plan = {}
    for year in sorted(caps):
        plan[year] = min(caps[year], round(target * caps[year] / total_available))

    # Rounding rarely lands exactly on the target; top up or trim from the years with
    # the most headroom so the fix is spread rather than dumped on one year.
    while sum(plan.values()) != target:
        short = target - sum(plan.values())
        order = sorted(caps, key=lambda y: caps[y] - plan[y], reverse=(short > 0))
        for year in order:
            if short > 0 and plan[year] < caps[year]:
                plan[year] += 1
            elif short < 0 and plan[year] > 0:
                plan[year] -= 1
            else:
                continue
            break
        else:
            break
    return plan, sum(plan.values())


def draw(rows, plan, seed):
    """Sample the planned number from each year, deterministically."""
    rng = random.Random(seed)
    by_year = collections.defaultdict(list)
    for row in rows:
        by_year[row["Year"].strip()].append(row)
    chosen = []
    for year in sorted(plan):
        pool = sorted(by_year.get(year, []), key=lambda r: r["TGC_sangerlane"])
        chosen.extend(rng.sample(pool, plan[year]))
    return chosen


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--table", default=Path("data/TGC_data.csv"), type=Path)
    parser.add_argument("--outdir", default=Path("data"), type=Path)
    parser.add_argument("--per-group", type=int, default=100)
    parser.add_argument("--country", default="Pakistan")
    parser.add_argument("--years", default="2016-2018")
    parser.add_argument("--case-genotype", default="4.3.1.1.P1")
    parser.add_argument("--control-genotype", default="4.3.1.1")
    parser.add_argument("--seed", type=int, default=11,
                        help="fixed so the same 200 genomes are chosen every run")
    parser.add_argument("--refresh", action="store_true")
    args = parser.parse_args()

    first, last = (int(x) for x in args.years.split("-"))
    rows = fetch_table(args.table, args.refresh)
    print(f"  {len(rows):,} genomes in the consortium table")

    # ---- filters, reported one at a time so a surprise is visible ------------------
    def keep(rows, label, test):
        out = [r for r in rows if test(r)]
        print(f"  {label:<44} {len(rows):>6} -> {len(out):>5}")
        return out

    print("\nFiltering:")
    pool = keep(rows, "assembly not flagged for exclusion",
                lambda r: not truthy(r["exclude_assembly"]))
    pool = keep(pool, f"country is {args.country}",
                lambda r: r["Country"].strip() == args.country)
    pool = keep(pool, f"year in {first}-{last}",
                lambda r: r["Year"].strip().isdigit() and first <= int(r["Year"]) <= last)
    pool = keep(pool, "untargeted surveillance only",
                lambda r: truthy(r["untargetedSurveillance"]))
    pool = keep(pool, "has an assembly identifier",
                lambda r: bool(r["TGC_sangerlane"].strip()))

    cases = [r for r in pool
             if truthy(r["XDR"]) and r["Final_genotype"].strip() == args.case_genotype]
    controls = [r for r in pool
                if not truthy(r["XDR"])
                and r["Final_genotype"].strip() == args.control_genotype]
    print(f"\n  cases    XDR, genotype {args.case_genotype:<12} {len(cases)}")
    print(f"  controls non-XDR, genotype {args.control_genotype:<12} {len(controls)}")

    if min(len(cases), len(controls)) == 0:
        sys.exit("one of the groups is empty; check the genotype names against the table")

    # ---- year matching --------------------------------------------------------------
    plan, achieved = year_matched_plan(cases, controls, args.per_group)
    print(f"\nYear-matched plan, {achieved} per group:")
    case_years = collections.Counter(r["Year"].strip() for r in cases)
    control_years = collections.Counter(r["Year"].strip() for r in controls)
    for year in sorted(plan):
        print(f"  {year}: take {plan[year]:>3} from each "
              f"(available: {case_years[year]} cases, {control_years[year]} controls)")

    selected = ([(r, "XDR") for r in draw(cases, plan, args.seed)]
                + [(r, "non-XDR") for r in draw(controls, plan, args.seed + 1)])

    # ---- write ----------------------------------------------------------------------
    args.outdir.mkdir(parents=True, exist_ok=True)
    out = args.outdir / "sample_sheet.tsv"
    columns = (["sample", "group", "year", "genotype", "country",
                "data_accession", "sample_accession", "n50", "contigs"]
               + CONSORTIUM_CALLS)
    with out.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        for row, group in sorted(selected, key=lambda x: (x[1], x[0]["Year"],
                                                          x[0]["TGC_sangerlane"])):
            writer.writerow([
                row["TGC_sangerlane"].strip(), group, row["Year"].strip(),
                row["Final_genotype"].strip(), row["Country"].strip(),
                row["Data Accession"].strip(), row["Sample Accession"].strip(),
                row["N50"].strip(), row["NO. CONTIGS"].strip(),
            ] + [row.get(c, "").strip() for c in CONSORTIUM_CALLS])

    print(f"\nWrote {out}  ({len(selected)} genomes)")

    # ---- a look at what was chosen, before any tool runs ----------------------------
    print("\nConsortium's own calls for the selected genomes "
          "(the reference our tools get compared against):")
    print(f"  {'':<22}{'XDR':>10}{'non-XDR':>12}")
    for call in ["blaCTX-M-15_23", "qnrS", "gyrA_S83F", "acrB_R717Q", "MDR"]:
        counts = {}
        for group in ("XDR", "non-XDR"):
            members = [r for r, g in selected if g == group]
            counts[group] = sum(1 for r in members
                                if r.get(call, "").strip() not in ("", "0", "NA", "-")
                                and not (call in ("MDR",) and not truthy(r.get(call, ""))))
        print(f"  {call:<22}{counts['XDR']:>10}{counts['non-XDR']:>12}")

    inc = collections.Counter()
    for row, group in selected:
        for token in (row.get("Inc Types", "") or "").replace(";", ",").split(","):
            token = token.strip()
            if token and token != "NA":
                inc[(group, token)] += 1
    print("\n  plasmid replicons reported by the consortium:")
    for group in ("XDR", "non-XDR"):
        items = {k[1]: v for k, v in inc.items() if k[0] == group}
        top = ", ".join(f"{k} {v}" for k, v in sorted(items.items(),
                                                      key=lambda x: -x[1])[:4]) or "none"
        print(f"    {group:<10}{top}")

    print(f"\nTarballs needed for these genomes:")
    for genotype in sorted({r["Final_genotype"].strip() for r, _ in selected}):
        n = sum(1 for r, _ in selected if r["Final_genotype"].strip() == genotype)
        print(f"  gt{genotype}.tar   {n} genomes")


if __name__ == "__main__":
    main()
