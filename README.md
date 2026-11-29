# XDR *Salmonella* Typhi: an independent check on published resistance calls

Two hundred typhoid genomes from Pakistan, run through four resistance-gene tools, and the
results checked against what the group who published them reported. Six standalone scripts,
no workflow framework.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/group_contrast_dark.png">
  <img alt="Prevalence of each resistance gene, mutation and plasmid replicon in the XDR and non-XDR groups, sorted into four zones" src="results/figures/group_contrast_light.png">
</picture>

## Findings

**One plasmid separates the XDR strain from its closest relatives, and nothing else does.**

Three features are in all 100 XDR genomes and none of the 99 controls: `blaCTX-M-15`, which
breaks ceftriaxone; `qnrS1`, which blocks ciprofloxacin; and `IncY`, which is the plasmid
carrying both. They move together because they are one physical object.

**The fluoroquinolone mutation was already everywhere.** `gyrA_S83F` is in 100 of 100 XDR
genomes and 98 of 99 controls. The usual summary of the 2016 Sindh outbreak says the strain
became resistant to fluoroquinolones and ceftriaxone at once. It did not. Fluoroquinolones
were already compromised across this population, and the plasmid's real contribution was
ceftriaxone, the drug that still worked.

Seven older resistance genes sit at 80 to 100 percent in *both* groups. They are background
from the MDR era, not part of what happened in 2016.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/presence_heatmap_dark.png">
  <img alt="Every genome against every feature; the XDR block is near-solid, the control block is ragged" src="results/figures/presence_heatmap_light.png">
</picture>

The shape of that heatmap is itself a result. The XDR block is almost solid because those
genomes are a clone: one strain spread, so every descendant carries the same set. The
controls are a population, and each has its own combination.

**Independent tools reproduce the published calls.** Across eight acquired genes and 199
genomes, 1,585 of 1,592 calls agree, which is 99.56 percent. Seven of the eight genes agree
perfectly (Cohen's kappa 1.000).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/concordance_dark.png">
  <img alt="Our per-gene counts against the consortium's; eight of ten features coincide exactly" src="results/figures/concordance_light.png">
</picture>

Both disagreements have a mechanism rather than being unexplained noise. `sul2` is 7 apart
because in 19 genomes the gene sits at the broken end of an assembly fragment, and ResFinder
has no rule for that. `parE_L416F` is 8 apart because AMRFinderPlus sees exactly the same
residue in exactly the same 8 genomes and chooses to tag it `[UNKNOWN]` instead of calling
resistance. That is a curation disagreement, not a detection failure.

Two results about the tools rather than the bacteria:

**A replicon that looked real was a settings artefact.** Standalone PlasmidFinder reported
IncQ1 in 153 of 199 genomes. The consortium reports it in none, and ABRicate's copy of the
*same database* reports it in none. Put both programs on the same identity and coverage
floor and the 153 disagreements become 0. Every hit covered 66.5 percent of the reference
and no more. The two programs ship different defaults, and nothing else was going on.

**A 192-genome "miss" was a filing difference.** AMRFinderPlus appears to miss `qacEdelta1`
in 192 genomes. It finds it every time and classifies it as biocide and stress resistance
rather than antibiotic resistance, so it lands in a different column. Comparing tools
within a category hides this.

## The data

The [Global Typhoid Genomics Consortium](https://github.com/typhoidgenomics/TyphoidGenomicsConsortiumWG1)
is about a
hundred labs that pooled their *S.* Typhi genomes into one collection and re-analysed all of
them the same way, so sequences from different countries can actually be compared. Their
table covers 13,002 genomes: one row each, with year, country, genotype and the resistance
genes they found. It is 7.9 MB of text and contains no DNA.

Script 01 reads that table and picks 200 genomes:

| filter | why |
|---|---|
| Pakistan, 2017 and 2018 | where and when the XDR clone spread |
| genotype 4.3.1.1.P1 against 4.3.1.1 | the XDR clone against its immediate ancestor, so the two groups differ by the outbreak and little else |
| untargeted surveillance only | 86 of the available XDR genomes come from targeted AMR investigation, which would load the case group with resistance by construction |
| matched on year | XDR genomes skew to 2018 and controls to 2017, so without matching the comparison is partly a comparison of years |

Assemblies come from ENA, one file per genome, each checked against ENA's own md5. That is
311 MB and about nine minutes. The consortium publishes the same assemblies on figshare in
82 tarballs, which measured at 7.1 hours for the two needed here; `scripts/02` documents the
trade-off.

One genome is dropped at QC with 871 contigs against a median of 65. **Final set: 199
genomes, 100 XDR and 99 controls.** Nothing under `data/`, `db/` or `results/` is committed
except the figures.

## Overall workflow

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/workflow_dark.png">
  <img alt="Workflow: the consortium table selects 200 genomes and ENA supplies their assemblies; each assembly fans out into five searches across four tools, which converge into one presence matrix; that matrix is then compared against the consortium's published calls and the tools against each other." src="results/figures/workflow_light.png">
</picture>

Colour groups the six steps into three ideas: where the data comes from, building the
matrix, and what the matrix is then asked. The fan-out and fan-in in the middle is the part
worth looking at. Four tools over the same 200 assemblies is redundant by construction, and
that redundancy is the instrument: the disagreements that survive reconciliation are the
result, not noise to be averaged away. Most AMR surveys run one tool and report what it
says.

Six steps, each a standalone command with its own `--help`. They are not wired together,
because this is an analysis of a fixed dataset rather than a pipeline anyone will re-point
at new data.

| step | what happens |
|---|---|
| 01 | download the consortium table, apply the filters above, write the sample sheet |
| 02 | fetch 200 assemblies from ENA, verify every md5, refuse to mix sources |
| 03 | five searches per genome with four tools, resumable, results indexed by assembly |
| 04 | reconcile four naming conventions into presence/absence matrices |
| 05 | compare against the consortium's calls, and the tools against each other |
| 06 | three figures, light and dark |

**Step 03 runs five searches per genome on purpose.** AMRFinderPlus for acquired genes and
point mutations, ABRicate against ResFinder and against CARD, ABRicate against its bundled
PlasmidFinder database, and standalone PlasmidFinder. The question this project asks is
whether independent tools agree, so the overlap is the instrument and the disagreements are
the result.

**Step 04 is where the answer is decided.** Those five searches produce four formats with
four naming conventions: `blaCTX-M-15` in one, `blaCTX-M-15_23` in another, `IncFIB(pHCM2)_1_pHCM2`
in a third. Nothing can be compared until those are reconciled, and a careless reconciliation
invents disagreements that are not there. The script writes down every judgement it makes
into `results/matrix/name_reconciliation.tsv` so the output of step 05 can be trusted.

## Things that fail quietly

Each of these gives you a wrong answer without an error message.

> **AMRFinderPlus needs `--organism Salmonella`.** Without it the tool reports acquired genes
> and silently skips point mutations. That is half of this project, including `gyrA_S83F`,
> and nothing in the output says anything is missing.

> **A mutation identifier names the residue that was observed, not the one you asked about.**
> There is no `gyrA_D87N` row to look for. If position 87 holds the wild-type D, the row is
> `gyrA_D87D`. Grepping for the mutation you expect finds nothing and looks like absence.

> **PlasmidFinder 3.0.3 needs `-j`.** Without it the tool writes BLAST XML into a temp
> directory, produces no results table, and exits 0.

> **Default thresholds are not comparable between tools.** The IncQ1 result above is the
> whole demonstration: same database, two programs, 153 disagreements that are entirely the
> defaults.

> **ABRicate and AMRFinderPlus cannot share a conda environment.** ABRicate depends on
> blast-legacy from 2011, which pins curl to the 7.x series, while AMRFinderPlus 4.2 needs
> libcurl 8.17 or newer. Conda does not fail fast on this; it spends several minutes looking
> for a solution that does not exist, which reads as a hang.

## Running it

Two environments, because of the conflict above. The scripts invoke each tool by path, so it
does not matter which one you launch from.

```bash
conda env create -f environment.yml            # AMRFinderPlus, PlasmidFinder, analysis
conda env create -f environment-abricate.yml   # ABRicate, alone
conda activate typhi

amrfinder -u                                   # one-time, 245 MB gene catalogue

python scripts/01_select_genomes.py
python scripts/02_download_assemblies.py --jobs 12
python scripts/03_run_amr_tools.py
python scripts/04_build_matrix.py
python scripts/05_compare_calls.py
python scripts/06_figures.py
```

About 311 MB of assemblies and 245 MB of databases to download. Step 02 takes nine minutes
on a decent connection; step 03 is the long one at roughly 38 seconds per genome with two
running in parallel, so a little over two hours. Steps 02 and 03 both resume, so an
interrupted run picks up where it stopped.

If you are on a VPN, turn it off for step 02. A VPN measured here at 364 B/s against
21 KB/s without, a factor of 58, and ENA also started returning 403s through it.

## Limitations

**Gene presence is not resistance.** Everything here is sequence. Whether a gene is expressed,
and whether the strain actually survives the drug, needs a laboratory.

**Concordance is agreement, not accuracy.** Where our calls and the consortium's differ,
neither side is known to be right. Agreement between independent tools is evidence that the
calls are reproducible, which is a weaker and more honest claim.

**These are short-read assemblies.** Plasmids come out in fragments, so a replicon can be
detected but the plasmid cannot be reconstructed. "This genome carries IncY" is supported;
"this plasmid carries these genes" is not.

**One country, two years, 199 genomes.** The design is deliberately narrow so that the two
groups differ by as little as possible. It says nothing about typhoid elsewhere.

## Repository layout

```
scripts/               six steps, each a standalone argparse command
                       plus make_workflow_figure.py, which draws the diagram above
                       and needs Chromium rather than anything in environment.yml
results/matrix/        presence/absence matrices and the reconciliation report
results/compare/       concordance against the consortium, and tool against tool
results/figures/       three figures and the workflow diagram, light and dark
environment.yml        AMRFinderPlus, PlasmidFinder, analysis
environment-abricate.yml   ABRicate, which cannot live with the above
```

`data/`, `db/` and the per-genome tool output are not committed. The scripts download or
regenerate them.

## Software

AMRFinderPlus 4.2.7 (database 2026-10-29.1), ABRicate 1.4.0 against ResFinder, CARD and its
bundled PlasmidFinder snapshot, PlasmidFinder 3.0.3 (database 2.2.0). Exact versions, database
builds and the commit of the PlasmidFinder database are recorded at run time in
`results/tool_versions.json`.

## Author

**Muhammad Ahsan Rafi**
M.S. Industrial Biotechnology, Atta-ur-Rahman School of Applied Biosciences (ASAB),
National University of Sciences and Technology (NUST), Islamabad.

[github.com/ahsan-omics](https://github.com/ahsan-omics)

## Licence

MIT. See [LICENSE](LICENSE).
