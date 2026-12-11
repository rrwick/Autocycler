# Plan: Autocycler assembly with polishing (by Ryan Wick)

Status: draft for discussion. This is a big-picture plan. CLI syntax, report implementation and
tool-specific settings are deliberately left for later.



## Goal

A new single-script pipeline (separate from `Fast_Autocycler_with_Flye_fallback_by_Ryan_Wick`)
that takes long reads (and optionally short reads) and always tries to produce a finished,
rotated and polished assembly, as both FASTA and GFA, plus a report showing how well each step
went.

It builds on the Fast Autocycler pipeline: same input handling (FASTQ/uBAM), genome size
estimation, Rasusa-downsampled Flye assembly, and Autocycler run with the Flye assembly as an
input. The main additions are:

1. Merging Flye and Autocycler results per replicon, instead of all-or-nothing fallback.
2. Carrying an assembly graph through the whole pipeline, whichever tier the result came from.
3. More flexible choice of input assemblers and read subset count.
4. Rotating circular contigs with Dnaapler.
5. Long-read polishing with Dorado polish, and short-read polishing with Polypolish and Pypolca.
6. A text report and an HTML report.
7. Resuming an interrupted run.



## Pipeline overview

```
reads ──► read stats, genome size
      ├─► Rasusa (100×) ──► Flye ──► Flye contig graph (GFA)
      └─► Autocycler (subsample, input assemblies + Flye, compress, cluster, trim, resolve, combine)
                                 │
            Flye contig graph + Autocycler clusters
                                 ▼
                 Tier selection and merge ──► merged GFA
                                 ▼
                       Dnaapler (GFA input)
                                 ▼
     GFA→FASTA ─► Dorado polish ─► Polypolish ─► Pypolca ─► FASTA→GFA   (short-read steps optional)
                                 ▼
          assembly.gfa, assembly.fasta, report.txt, report.html
```



## 1. Inputs and setup

* Long reads: FASTQ (optionally gzipped) or uBAM. As before, no read QC: reads must be ready for
  assembly.
* Short reads (optional): paired-end is required. Unpaired (single file) is nice-to-have, if
  Polypolish and Pypolca handle it well.
* Read stats, genome size estimation (or user-supplied) and depth estimate, as in the Fast pipeline.



## 2. Flye assembly and Flye contig graph

* Flye on Rasusa-downsampled reads (100×), as in the Fast pipeline.
* **Flye contig graph** (`flye_contig_graph.py`). Flye's `assembly.fasta` can have overlapping
  circular ends, doubled small plasmids and redundant contigs, and its `assembly_graph.gfa` is
  often less resolved than the FASTA. So we clean up the FASTA contigs with Autocycler and build a
  simple GFA:
  * Autocycler compress and cluster on the Flye assembly alone (`--no_refine --cutoff 0.1`, so
    near-identical contigs share a cluster).
  * Drop `qc_fail` clusters (contigs contained in other contigs).
  * Autocycler trim each remaining cluster, and keep the deepest contig (Flye's `cov.`) per
    cluster.
  * Only self-links, no links between contigs. A trimmed contig gets a circular or hairpin link
    if trimming found that overlap. An untrimmed contig gets a circular link if Flye called it
    circular.
  * Also writes a table: one row per Flye contig with status (kept/contained/lower_depth/
    too_short), bases trimmed and links.
  * Tested on 136 Flye assemblies against Autocycler assemblies (`assess_flye_contig_graph.py`):
    extra bases never increased and fell by ~68% overall. Missing bases rose slightly in 9
    samples, mostly from dropped repeat copies (harmless) and two over-trims at tandem repeats
    near circular junctions. Known limits, left as is: inverted dimers of small plasmids, chimeric
    Flye contigs and dimers where trimming keeps the worse copy.
* This graph serves as the tier 3 output and as the source of Flye pieces in tier 2.



## 3. Autocycler

* The input assemblers are configurable: easy to add or remove any of them (including Canu), with
  per-assembler weights kept in one place in the script.
* Read subset count is configurable (2 to 4).
* The 100× Flye assembly is **always** an Autocycler input. It isn't optional, because the merge
  step uses `clustering.tsv` to see which cluster each Flye contig landed in.
* Keep the clustering outputs (`clustering.tsv`, `clustering.newick`, per-cluster graphs). The
  merge step and the report both need them.



## 4. Tier selection and merge

> **This is the trickiest part of the pipeline, and the logic below is a starting point. Expect
> it to change after testing on real data, especially difficult read sets.** Keep this code
> isolated and its decisions well logged, so it's easy to see why a run ended up in a given tier
> and to change the rules.

### Per-cluster classification (QC-pass clusters only)

| Autocycler cluster state | Flye contigs in cluster? | Final source for that cluster |
|---|---|---|
| Resolved (exactly one unitig) | any | Autocycler unitig |
| Unresolved (>1 unitig) | yes | Flye contig(s) in that cluster, with their self-links |
| Unresolved (>1 unitig) | no | Autocycler cluster graph, left fragmented |

* Circularity isn't checked separately. It comes naturally from Autocycler (or from the Flye
  graph).
* `qc_fail` clusters are left out, including the Flye contigs in them. Flye often makes extra
  contigs that don't belong in the final assembly.
* No rules refer to "the chromosome". Everything is per cluster, which also handles bacteria
  with several chromosomes.

### Tiers

1. **100% Autocycler:** every QC-pass cluster is resolved.
2. **Mix:** at least one cluster needed Flye or was left fragmented.
3. **100% Flye:** used when:
   * Autocycler failed outright (a stage crashed, no QC-pass clusters, no consensus), or
   * the tier 1/2 result fails a **completeness check** against Flye and/or the genome size
     (for example, a long, deep Flye contig landed in `qc_fail`, or the merged assembly is much
     smaller than Flye's or the estimated genome size). The exact rule is to be worked out during
     development. It might also be a warning rather than a full fallback.

If tier 3 is needed but Flye produced nothing, exit with an error.

### Graph merging

* Combine the selected pieces into one GFA. Autocycler clusters are separate components. Flye
  pieces have only self-links, so each is its own component too.
* Each final segment and contig records its source (`autocycler` or `flye`), its cluster, whether
  it's circular, and its depth, in the GFA/FASTA headers and in the report.



## 5. Dnaapler

* Run on the merged GFA, so it can use graph circularity to decide which sequences can be rotated.
* Runs before polishing, so polishing changes are in final coordinates.



## 6. Polishing

### GFA↔FASTA round trip

* Write all segments to FASTA, including small and fragmented ones, so reads have somewhere to
  align and don't mis-align onto other sequences.
* Polish, then put the polished sequences back into their GFA segments.
* **Don't trust changes in small segments.** Discard polishing changes in segments below a length
  threshold (to be decided) and keep their unpolished sequence.
* Things to think through:
  * Changes near segment ends in fragmented graphs, and whether link overlaps stay valid. Ideally
    every segment has 0-overlap links, so swapping in new sequences is safe.
  * Circular junctions: after Dnaapler, the start/end of a circular sequence is at the
    replication origin, and the polishers need to handle it.

### Steps

1. **Dorado polish** (ONT reads only), likely with the bacterial model (`bac@v2`). Details
   deferred: on by default or not, how to get the basecalling model when input is plain FASTQ,
   GPU vs CPU. Long-read polishing for PacBio reads is also deferred.
2. **Polypolish**, then **Pypolca** (only when short reads are given).

### Change tracking

* After each step, record every change (position, type, size) per contig, for example by aligning
  the before and after sequences.
* Flag clusters of changes close together. That's a red flag for a misassembly or a repeat issue.



## 7. Report

A plain-text report (easy to read in a terminal) and an HTML report. How they're built is
deferred until the contents are settled. Candidate contents:

* Input read stats, genome size, depth.
* Input assembly table: per assembler and subset, success/fail/timeout, size, contig count,
  runtime.
* Autocycler clustering tree, coloured by cluster, with QC pass/fail and the Flye contigs marked.
* Per-cluster outcome: which source was chosen and why. Which tier, and why.
* Final contig table: length, circular, depth, source, rotated, and perhaps PLSDB hits.
* Polishing: change counts per step and contig, a map of where changes fall along each contig,
  and flagged clusters of changes.
* Bandage image of the final assembly graph.
* All warnings in one place.



## 8. Practicalities

* Resume: rerunning into an existing output directory skips stages that already finished.
* Logging, cleanup levels and dependency checks like the Fast pipeline, with dependencies checked
  only for the tools a run will actually use.
* Standalone Python script and README in this directory.



## Open questions (to revisit)

* The exact completeness check that triggers tier 3 (or a warning).
* Length threshold for trusting polishing changes.
* Dorado polish details (defaults, model selection, PacBio).
* Whether unpaired short reads are supported.
* Report format and implementation. Whether to keep the Plassembler/PLSDB summary.



## Development and testing

* Test datasets that hit each tier: a clean genome (tier 1), a genome with one hard replicon
  (tier 2), and a poor read set, such as low depth, short reads or contamination (tier 3).
* Include a genome with several chromosomes, and one with small plasmids.
* Use real-world runs to tune the merge and completeness rules (section 4).
