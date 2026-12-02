# Discovery of new SINE insertions from short reads (design, not yet built)

Status: DESIGN for the owner's approval (2026-12-02). Nothing here is implemented yet.

## Question

For one individual sequenced with Illumina 2x150 WGS, list the SINE insertions that are **absent from the reference
assembly** (new insertions), each with its insertion site, the SINE (bank consensus), and the read evidence; then genotype
every candidate in every sample with `sine_genotype.py call`. Subfamily typing is out of scope (owner, 2026-12-02).
First use: *Rhinolophus hipposideros*, reference mRhiHip2 hap1 (`rhi`), samples from PRJNA1335558.

Why our own step and not TypeSINE `denovo` (code review of upstream 39af1f6:
`C:\work\Chiroptera\rhip_shortread\typesine_code_review.md`): it uses only the SINE 5' junction, single reads, seeds from
30-mers seen >100 times in the reference (young subfamilies invisible), one read is enough, and its cohort merge drops
loci homozygous in every sample.

## Inputs

- reference FASTA + .fai (`rhi.fna`)
- SINE bank (the consensuses used for the reference run, e.g. `bank21_nor1.fa`)
- reference SINE loci: the SINEderella loci list of the same reference (`sinederella_bed.py RUN -o rhi-BANK.bed`)
- reads of one sample (paired FASTQ or .sra)

## Steps (each reads the previous step's file)

1. **fish** - keep only read pairs where either mate shares k-mers with the bank (fast-read-fishing / scfish2, both
   strands, k = 25). New insertions are young, so close to their consensus; this keeps a few % of the reads and avoids a
   whole-genome BAM. Output: `fished_R1.fq.gz`, `fished_R2.fq.gz`.
2. **map** - bwa mem the fished pairs to the reference (full genome index). Output: `fished.bam` (sorted).
3. **evidence** - per read pair, classify against the reference and the bank:
   - *split read*: a read mapped with MAPQ >= Q in unique sequence and a soft clip >= C bp whose clipped part matches the bank
     (ssearch36 / or bwa to the bank) - gives the exact junction and which SINE end (5' head or 3' tail / poly(A));
   - *anchored pair*: one mate mapped with MAPQ >= Q, its mate unmapped or multi-mapped AND matching the bank - gives side
     and orientation within one insert size.
   Reads inside or within W bp of a reference SINE locus of the same family are set aside (they explain reference copies).
4. **cluster** - group evidence by position and orientation: left-side anchors (pointing right) and right-side anchors
   (pointing left) within one insert size. A candidate needs evidence from BOTH sides (5' and 3' junction) with >= N reads
   in total. Split-read clip positions give the breakpoints; the overlap between the two breakpoints is the TSD, recorded
   as a fact, never used to accept or reject.
5. **templates** - for each candidate write the two alleles in `sine_genotype.py` template format (`tpl.fa`, `tpl.tsv`):
   P = left flank + SINE (bank consensus of the best-matching clips, ends from the clipped reads) + right flank;
   A = the reference sequence across the site. Flanks must be unique in the reference (same test as the existing loci).
6. **genotype** - map every sample's fished reads to the templates and run `sine_genotype.py call`; combine with
   `genotype`. A locus is reported as new if it is 0/1 or 1/1 in some sample with GQ >= G.

## Control with a known answer (before any real sample)

- Toy: one chromosome with planted insertions (fresh and 5 %-diverged copies of bank consensuses, with TSDs, some next to
  reference SINEs), reads simulated with `tests/simulate_reads.py`.
- Real truth: simulate 2x150 reads from hap2 (`rhi2`) and run discovery against hap1 (`rhi`); the truth is the SINE_orth_loc
  rhi x rhi2 comparison (copies present in hap2, absent in hap1). Report recall and false calls per threshold.

- Further real controls (owner, 2026-12-02), any individual with short reads AND both haplotypes assembled, truth from
  SINE_orth_loc between its haplotypes: *Darevskia* (hybrid parthenogens, phased subgenomes; Illumina on
  KIT `/data/V/toki/Darevskia_reads/`; existing 7-genome SINE_orth_loc v2 runs), other bats, talpids, *Sicista trizona*
  (hap1/hap2 on therioserver). Which ones: to choose after the toy.

## Parameters (owner approved the proposed values 2026-12-02; the control measures them)

| name | proposed | meaning |
| :- | :- | :- |
| Q | 20 | minimum MAPQ of an anchor read |
| C | 20 bp | minimum soft clip matched to the bank |
| N | 3 | minimum supporting reads per candidate, with both sides required |
| W | 50 bp | distance to a reference SINE locus of the same family that sets evidence aside |
| G | 20 | minimum GQ for a reported genotype |

## Where it runs

Monsoon (`/scratch/sk4386/rhip_re/`; reads there). Peak disk per sample: the .sra (up to ~17 GB) + fished FASTQ + BAM
(estimate after the toy). Compute on SLURM nodes, not the login node.
