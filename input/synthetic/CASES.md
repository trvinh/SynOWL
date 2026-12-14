# Synthetic dataset

The ortholog table is written twice, in both shapes SynOWL accepts:

* `orthologs.tsv` — four columns, assembly in its own column.
* `orthologs.phyloprofile` — fDOG shape, *no* assembly column: it is folded
  into the composite ortholog id as
  `A|SYNTH@tax01_conserved@01|tax01_conserved_A1|1`, where `01` is the assembly
  number. Run it with `--assembly-prefix ASM` to turn `01` back into `ASM01`,
  the way `--assembly-prefix GCF_` turns `000005845` into `GCF_000005845.1`.
  The two files give byte-identical output.

Two clusters, because they demonstrate different things.

## The tight cluster: `A B C D` on `c1`

Every synteny edge case, small enough to check by eye.

| taxon | what it tests |
|---|---|
| `tax01_conserved` | case 1 - perfectly conserved, max_gap 0 |
| `tax02_inserted` | case 2 - inserted genes, max_gap 2 -> conserved at cutoff 3 |
| `tax03_cutoff` | case 3 - max_gap 5 -> not_syntenic at cutoff 3 |
| `tax04_rearranged` | case 4 - internal gene-order rearrangement A C B D |
| `tax05_reversed` | case 5 - reversed block with flipped strands -> conserved_reversed |
| `tax06_diff_contigs` | case 6 - D on another contig -> different_contigs |
| `tax07_missing_seed` | case 7 - C absent from the genome -> partially_conserved |
| `tax08_multi_ortholog` | case 8 - two ortholog copies; the A2/B2/C1/D1 block must win |
| `tax09_contig_end` | case 9 - anchors at both contig ends, D missing -> contig_boundary |
| `tax10_dup_contigs` | case 10 - copies split over two contigs, never merged |
| `tax11_reversed_nostrand` | reversed gene order but strands unchanged -> strand_inconsistent |
| `tax12_no_orthologs` | no seed ortholog at all -> missing |
| `tax13_tandem_dup` | tandem duplication of B -> a duplicate, not a rearrangement |
| `tax14_reversed_gaps` | reversed block with insertions, max_gap 2 |
| `tax15_dispersed_copy` | intact region plus one stray copy of B elsewhere -> dispersed_copies |
| `tax16_duplicated_locus` | the whole neighbourhood present twice on two contigs -> duplicated_locus |
| `tax17_score_pick` | two identical loci; the higher-scoring copies must win the tiebreak |

## The sparse cluster: `w1 … w8` on `cw`

Eight seeds, unevenly spaced, with genes that have no orthologs sitting
between them — which is what a real gene cluster looks like, and the only
arrangement in which the two window units are different questions.

They are **not** a continuation of `A B C D`: they are a separate cluster on a
separate contig, which is why they are named `w1 … w8` and not `E … L`.
A window is counted along the contig its anchor sits on, so no window around
`D` reaches `w1`, at any size — and none around `w4` reaches `A`.

Reference arrangement, anchor `w4` at index 7:

```
 0 .   1 w1   2 .    3 .    4 w2   5 w3   6 .    7 w4   8 .    9 .
10 .  11 w5  12 w6  13 .   14 w7  15 .   16 .   17 .   18 .   19 w8
```

| window | seeds it yields |
|---|---|
| `--window-seed w4 --window-size 2` | `w2 w3 w4 w5 w6` — 5 seeds over 9 genes |
| `--window-seed w4 --window-size 2 --window-unit genes` | `w3 w4` — 2 seeds over 3 genes |
| `--window-seed w4 --window-size 1 --window-unit genes` | `w4` alone — no order left to judge |

| taxon | what it tests |
|---|---|
| `tax01_conserved` | window: the reference arrangement, unchanged |
| `tax02_inserted` | window: three genes inserted between w3 and w4 -> max_gap 3, still conserved |
| `tax04_rearranged` | window: w5 and w6 swapped, so a seed window around w4 is rearranged |
| `tax05_reversed` | window: the whole cluster inverted |
| `tax07_missing_seed` | window: w4 itself is absent -- the anchor of the demo window |
| `tax08_multi_ortholog` | window: w3, w4 and w5 each have a second copy far down the contig |
| `tax03_cutoff` | window: w2..w6 stretched past any sensible cutoff -> not_syntenic |
| `tax06_diff_contigs` | window: the window seeds straddle two contigs -> different_contigs |
| `tax15_dispersed_copy` | window: intact, plus one stray copy of w4 far away -> dispersed_copies |
| `tax09_contig_end` | window: the cluster runs off the end of the contig after w6 |
| `tax13_tandem_dup` | window: w4 duplicated in tandem |
| `tax16_duplicated_locus` | window: the half-cluster w2..w6 repeated on a second contig |
| `tax14_reversed_gaps` | window: inverted and stretched, so the two units differ even reversed |

Taxa absent from that table carry no `cw` contig at all, so they are `missing`
in the window region — itself worth seeing in the plot.
