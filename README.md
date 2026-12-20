# Replicon junctions

Identify candidate chromosome–plasmid junctions in long reads and plot pairs of alignment coordinates. Each point comes from two adjacent 2,000 bp segments of one molecule. Multiple transitions can occur on the same read. The coordinates locate a region at segment resolution. They do not establish the exact breakpoint, the fraction of cells with an integration, or physical proximity between separate molecules.

This is a consolidated implementation of a set of Perl analysis scripts. It supports replay of saved segment assignments and analysis of newly mapped reads. It contains no study reads or assemblies.

## Quick start

Use Perl 5.16 or newer with its core modules. For the tests and replay there is no package installation or reference download. Run from this directory.

```sh
perl test.t
printf 'demo1\tGE2100|GE4100|SX850|SX2850|\t50\ndemo2\tSA1300|GE7000|\t50\n' > example.res
perl junctions.pl replay --tags SA,SX --out demo example.res
cat demo.counts.tsv
perl plot.pl 'Example=demo.junctions.tsv' > demo.svg
```

Expected output for the example is one transition and one supporting read for each tag. Use a new prefix for each run. The caller and replay command refuse to overwrite existing results.

## Replay archived assignments

```sh
perl junctions.pl replay --tags CA,CB,CC,SA,SG,SM,SX --out phase1 phase1.res
perl junctions.pl replay --tags CA,CB,CC,SA,SG,SM,SX --out phase2 phase2.res
perl plot.pl --tags SM,SX,SA,SG --xmax 3570023 --ymax 120000 \
    'Stationary phase=phase1.junctions.tsv' 'Exponential phase=phase2.junctions.tsv' > comparison.svg
```

The example file names stand for two input datasets. Use the complete tag list from your reference for replay. Select the plasmids to display separately with `plot.pl --tags`. The plotting limits are in bp and axis labels in kbp. Omit the limits to autoscale across panels. Adjust the limits for your reference.

A headerless `.res` file has three tab-separated columns per read.

1. A unique read identifier without whitespace.
2. Segment assignments in read order, each terminated by a vertical bar. For example, `GE1201|SX220,SA780||GE9401|` has four segments. The second has two hits and the third is unassigned. GE denotes the chromosome. Use distinct two-letter uppercase plasmid tags. SM, SX, SA and SG denote pSYSM, pSYSX, pSYSA and pSYSG. CA, CB and CC denote pCA2.4, pCB2.4 and pCC5.2. MX denotes pSYSMX.
3. The percentage of assigned segments attributed to plasmids. For the example above this is 33.3333333333333. The program checks this value against the assignments with a tolerance of 0.0001 percentage points. Remove console diagnostics from the input.

## Starting from reads

The optional wrapper requires Bash, classic BWA with the `mem` subcommand, and gzip for compressed reads. The `nanofilt` choice also requires NanoFilt. Prepare a plain multi-FASTA reference with one chromosome and all plasmids. Specify the exact FASTA IDs (first whitespace-delimited token), including any prefixes. For example, for entries named chr, pSYSX and pSYSA, run one of the following.

```sh
THREADS=4 bash run.sh legacy length reference.fa reads.fastq.gz chr SX=pSYSX,SA=pSYSA
THREADS=4 bash run.sh legacy nanofilt reference.fa reads.fastq.gz chr SX=pSYSX,SA=pSYSA
```

The wrapper indexes a temporary copy of the reference, streams the alignments, and prints the new output directory. Check the exit status and the COMPLETE file before using the output. Keep the logs and record the installed tool versions for each run. Input is plain or gzipped FASTA (wrapped lines supported) or four-line FASTQ with unique read IDs. The two preprocessing options are explicit.

- `length` retains reads of at least 10,000 bp.
- `nanofilt` runs `NanoFilt -q 7 -l 10000 --headcrop 50` on FASTQ first. The splitter then enforces a minimum length of 10,000 bp on its input. Do not trim preprocessed reads a second time.

For direct execution on already filtered reads, the equivalent mapping steps are below. Keep the unfiltered SAM in input order. The caller uses unmapped records to preserve the segment offsets, then excludes their alignments with the SAM flag 0x4. No separate SAMtools step is needed.

```sh
perl junctions.pl split --mode legacy reads.fa > segments.fa
bwa index reference.fa
bwa mem -t 4 reference.fa segments.fa > segments.sam
perl junctions.pl call --mode legacy --chr chr --plasmids SX=pSYSX,SA=pSYSA --out sample segments.sam
```

Each segment name must end in `|offset`, where the offset starts at zero and increases by 2,000 bp. All alignments for a segment must be contiguous, with exactly one primary record including the unmapped case. A coordinate-sorted or filtered SAM is unsuitable. The wrapper runs BWA-MEM with default alignment parameters and an explicit thread count.

## How assignments are made

Use the same mode for both splitting and calling.

- **legacy** reconstructs the historical segment-selection and assignment rules for comparison with earlier analyses. It retains a complete segment only if its end lies strictly before the end of the read. At exact multiples of 2,000 bp, the last complete segment is therefore omitted. The preliminary screen skips segment zero and requires at least three segments with chromosome hits and three without, counting unmapped segments in the latter category. For the final read of the input only, the original threshold was two of each. Input order can therefore matter.
- **primary** is an alternative for new analyses. It retains all complete segments and uses the primary mapped record of each segment, excluding secondary and supplementary alignments. It bypasses the legacy preliminary screen and chromosome-chain heuristic. Report this mode separately if used. It can change the results.

In legacy mode, adjacent chromosomal hits are checked for consistency. At offset i the displacement must be positive for a current SAM flag of zero and negative for any other mapped flag. Its absolute value must be strictly less than the last segment offset minus i. Only hits participating in a passing pair receive chromosome assignments. A position with no preceding candidate starts a new chain. When several pairs qualify, the last accepted assignment wins. This implementation preserves two limitations of the old rule. Nonzero flags do not always indicate reverse-strand mappings, and the final segment cannot pass the displacement test. A retained chromosome assignment takes priority over plasmid hits. Otherwise, all plasmid hits are stored in SAM order. The refactoring omits sample-specific restart offsets, read-ID exclusions, and debugging output.

In both modes, each assigned segment counts once. Let P be the number of plasmid segments and G the number of chromosome segments. Keep reads with **5 ≤ 100 P / (P + G) ≤ 95**. Empty assignments are excluded from the denominator and interrupt adjacency. For each immediately adjacent chromosome–plasmid pair in either order, use the first reported plasmid hit and the one-based leftmost alignment positions (SAM POS). An interval between alignments is not interpolated. Mappings in homologous regions require independent validation.

## Output files

| Suffix | Contents |
| --- | --- |
| `.res` | Retained read assignments from `call`. Can be used as input for `replay`. |
| `.junctions.tsv` | One row per transition, including read ID, zero-based offset of the earlier segment on the read, chromosome POS, plasmid tag and plasmid POS. Use this file for plots and counts. |
| `.counts.tsv` | Total transitions and distinct supporting read IDs per plasmid. A read can support more than one transition. |
| `.plot.csv` | Historical wide layout. The first line is the source basename, followed by a header and lexicographically sorted chromosome positions. Repeated chromosome-position/tag pairs keep the last value here only. |
| `.svg` | Vector scatter plot from the wrapper or `plot.pl`. |

## Validation and scope

The unit tests use synthetic inputs. They cover segment boundaries, terminal reads, both mapping directions, multiple alignments, unassigned gaps, the percentage cutoffs, repeated coordinates, read counts and SVG output. A replay of four archived assignment files reproduced all four reference CSV files byte for byte. This checks the path from stored assignments to coordinates. It does not validate the original basecalling and mapping runs. The position plots are descriptive and do not test for significant clustering.

The release covers chromosome–plasmid analysis. The separate plasmid–plasmid experiment and obsolete sample-specific debugging variants are outside this workflow.
