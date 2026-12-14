# SynOWL — the synteny algorithm

## 0. What is being asked

Given an ordered set of neighbouring **seed genes** in a reference species

```
A - B - C - D
```

and an ortholog table naming the counterpart of each seed in many other genomes,
decide for every genome whether that neighbourhood is still one block, and if so
in what shape. The decision is made on **gene order**, never on base pairs.

The pipeline for one (region, genome) pair:

```
ortholog table
      ↓ located in the GFF
occurrences (seed → gene, with contig + order index)
      ↓ grouped by contig, sorted by order index
      ↓ clustered where the gap exceeds --max-candidate-gap
candidate regions            (never span a contig, by construction)
      ↓ longest monotone subsequence over expected ranks
orientation + backbone + out-of-order / duplicate occurrences
      ↓ gaps, measured against the reference's own gaps (§5)
      ↓ contig truncation, strand concordance
metrics (all cutoff independent)
      ↓ rank_key(cutoff)          ← the only cutoff-dependent steps
best candidate
      ↓ classify(cutoff)
status
```

## 1. Units

**Genome, not taxon.** The analysis unit is `(taxon_id, assembly_id)`. One NCBI
taxon frequently has dozens of assemblies, and a syntenic region can never span
two assemblies. `taxon_id` survives as a label and a filter.

**Gene order index, not coordinates.** Every gene on a contig gets a 0-based rank
after sorting by `(start, end)`. The number of genes between two genes on the
same contig is `idx_b - idx_a - 1`. Base pairs are carried only for tooltips and
the output tables.

## 1b. The reference frame

Everything downstream is expressed as a *seed rank*: seed 0, seed 1, seed 2 …
Order preserved means ranks ascending; `conserved_reversed` means ranks
descending. So the ranks are not a neutral coordinate system — they are a claim
about which arrangement is "the right way round", and that claim belongs to the
reference.

When `--reference-gff` names one of the analysed assemblies, the region is first
located *in the reference itself*, by exactly the machinery of sections 2-4:
orthologs from the table, clustered into candidates, ranked, best one wins. The
winning candidate then defines the frame:

| what | before | after |
| --- | --- | --- |
| seed rank | position in the user's seed file | position along the reference contig, ascending |
| reference line | the seed genes, adjacent | the real interval: anchors, the genes between them, `--flank` on each side |
| the reference genome's own row | present, trivially `conserved` | dropped |

The consequence is deliberate and worth stating plainly: choose a reference whose
locus runs the other way and every other genome moves from `conserved` to
`conserved_reversed`. Nothing about those genomes changed; the question did.
`--keep-seed-order` and `--keep-reference-row` opt out of each half.

A reference with fewer than two locatable seeds cannot define an order, so the
seed file's order stands. So it does when the reference GFF is not one of the
analysed assemblies — a hand-made file of seed sequences, say — where there are no
orthologs to locate it through.

## 1c. Where the seed list comes from

Three ways in, all producing the same thing — an ordered list of seeds that
section 1b then re-frames on the reference:

1. a list the user gives (file, inline, or a regions file);
2. **one anchor seed and a window**, resolved against the reference;
3. nothing else — there is no inference from the ortholog table alone, because a
   table has no notion of which seeds are neighbours.

The window (2) has a choice buried in it that is worth making explicit, because
the two readings of "n genes upstream and downstream" are not approximations of
each other:

* **unit = seeds.** Locate every table seed in the reference, sort by gene
  index, and take the n entries either side of the anchor *in that sorted list*.
  Yields 2n+1 usable seeds by construction. Genes without orthologs are not
  counted, because counting them would buy nothing: a gene absent from the table
  cannot be found in any other genome, so it can neither support nor break
  synteny. It still appears, as context.
* **unit = genes.** Take contig indices `[anchor - n, anchor + n]` and keep the
  seeds that land inside. Faithful to the chromosome, and free to return one
  seed or none. That is not a failure — it is the finding that the gene's
  immediate neighbourhood is not covered by the profile — but with fewer than
  two seeds there is no order, no gap and no orientation to judge, so the run
  says so rather than reporting a region of one.

Both are counted **along a single contig** — the one the anchor sits on. A window
never crosses to another, at any size, because there is no gene-order distance
between two contigs to count: "three genes upstream" is undefined once you run
off the end. A cluster split across contigs needs one anchor per contig, and the
split is then visible as `different_contigs` in the result rather than being
silently stitched together.

Both need an anchor *position*, so both need the reference, and both resolve the
anchor through the ortholog table rather than by gene id: the reference carries
the seed ids themselves only when the seed list was named after it. An anchor
with several copies opens the window on the copy whose contig carries the most
other seeds — a window straddling two paralogous loci would describe neither.

## 2. Locating orthologs

A GFF's identifiers are not standardised, so `--id-attributes` gives an ordered
list of attribute keys. The first key present on a feature supplies the gene's
*primary* identifier (with an NCBI `cds-` / `gene-` prefix stripped for display);
**every** value of **any** listed key is additionally registered as an alias, so a
table referring to `WP_000718002.1`, `cds-WP_000718002.1` or the locus tag all
resolve to the same gene. Multi-line features sharing one identifier are merged
into a single gene spanning `min(start) .. max(end)`.

An ortholog id that resolves to several genes produces one occurrence per gene.
Nothing is silently dropped; ids present in the table but absent from the GFF are
reported in `GenomeResult.unlocated_orthologs`.

## 3. Candidate regions — how one-to-many orthology is resolved

Enumerating ortholog combinations is exponential (2 copies × 30 seeds ≈ 10⁹
combinations). Instead, candidates emerge from the genome's own geometry:

1. Group all occurrences **by contig** and sort by order index.
2. Walk the sorted list; start a **new candidate** whenever the gap *excess* to
   the previous occurrence -- the genes between the two, minus the genes the
   reference has between the same two seeds (§5) -- exceeds
   `--max-candidate-gap` (default `max(10, 3×cutoff)`).

Because the reference's own spacing is subtracted first, a locus that keeps the
reference layout is never split, however widely its seeds are spaced. A
reference with 14 and 36 genes between some of its seeds would, read in absolute
genes, break into three candidates at the default candidate gap; read against
itself it is one.

Copies of a seed that sit far apart — or on another contig — therefore land in
different candidates automatically. "Pick A2/B2 rather than A1/B1" is never a
per-gene choice; it is the consequence of ranking whole regions (§5).

`--max-candidate-gap` is the one parameter that requires a re-run to change: it
also caps the viewer's cutoff slider, because a larger cutoff would need
clustering that was never performed.

## 4. Order, orientation and rearrangement

Within a candidate, let `r₁ … rₘ` be the expected ranks of the occurrences in
**positional** order (rank = index of the seed in the supplied reference order).

* `LIS` = longest **strictly increasing** subsequence of the ranks;
* `LDS` = longest strictly decreasing subsequence (LIS of the negated ranks).

```
orientation = forward   if len(LIS) >= len(LDS)   else reverse
backbone    = the longer chain
```

Both are computed by patience sorting in `O(m log m)` and are deterministic —
ties always resolve to the left-most feasible tail, so the same input always
yields the same backbone.

Occurrences that are **not** on the backbone split into two kinds:

| kind | condition | meaning |
|---|---|---|
| duplicate | its seed is already on the backbone | a tandem/extra copy — *not* a rearrangement |
| out-of-order | its seed is not on the backbone | the backbone had to skip a seed — a genuine rearrangement |

`rearranged` is triggered only by out-of-order occurrences. `A B B C D` is a
duplication and stays `conserved`; `A C B D` is a rearrangement.

## 5. Gaps — counted beyond the reference

A seed neighbourhood is rarely a row of adjacent genes. In a real cluster the
seeds sit among genes the ortholog table does not cover, and those genes are
part of the reference itself. Counting them against the cutoff would make the
reference fail its own test. So every gap is read **relative to the gap the
reference has between the same two seeds**.

For two positionally consecutive occurrences `i` and `i+1` in a candidate,
carrying seeds `a` and `b`:

```
gapᵢ        = idxᵢ₊₁ - idxᵢ - 1                       genes between them here
ref_gapᵢ    = |ref_idx(b) - ref_idx(a)| - 1            genes between a and b in the reference
excessᵢ     = max(0, gapᵢ - ref_gapᵢ)                  genes this genome has in addition

max_gap_excess   = max(excess)      ← what the cutoff and the ranking read
total_gap_excess = Σ excess
max_gap, gaps    = the raw numbers, reported alongside
```

`ref_gap` is `0`, so the raw gap counts in full, whenever the reference cannot
say anything about that pair: no reference genome was given, the reference does
not carry one of the two seeds, the two seeds sit on different reference contigs,
or `a = b` (a tandem copy has no reference spacing).

Worked example, reference `A . . . . . B C . . . . . . D` (reference gaps 5, 0, 6),
cutoff 3:

| genome | gaps | reference gaps | excess | status |
| --- | --- | --- | --- | --- |
| same layout as the reference | 5, 0, 6 | 5, 0, 6 | 0, 0, 0 | `conserved` |
| tighter: `A B C D` | 0, 0, 0 | 5, 0, 6 | 0, 0, 0 | `conserved` |
| four genes inserted between B and C | 5, 4, 6 | 5, 0, 6 | 0, 4, 0 | `not_syntenic` |
| same, read with `--absolute-gaps` | 5, 0, 6 | 0, 0, 0 | 5, 0, 6 | `not_syntenic` |

A genome that is *tighter* than the reference is not penalised: lost
intervening genes do not break a neighbourhood, inserted ones do.

A missing seed does not create a gap of its own. With C absent, the gaps are
A→B and B→D, and the reference gap B→D spans C itself as well as the genes on
either side of it, so a lost seed costs nothing either.

`--absolute-gaps` switches the reference spacing off (every `ref_gap` is 0) and
restores the plain reading, `max_gap <= cutoff`. It is the right choice only
when the reference is an idealised row of adjacent seeds anyway.

## 6. Contigs

Because candidates are built per contig, **no candidate can ever span two
contigs**, and contigs are never concatenated. Two further signals are recorded:

* `truncated_start` / `truncated_end` — the outer anchor is the first/last gene
  of its contig, i.e. the neighbourhood runs into an assembly gap;
* `seeds_on_other_contigs` — seeds missing from this candidate that *do* occur
  elsewhere in the same assembly, on a different contig.

These separate three otherwise identical-looking partial regions: an assembly
break (`contig_boundary`), a genuine translocation (`different_contigs`), and a
real absence (`partially_conserved`).

## 7. Strand vs order — three independent things

| field | what it measures |
|---|---|
| `orientation` | direction of the **gene order** (forward / reverse), from LIS vs LDS |
| `strand_concordance` | fraction of seed orthologs whose GFF strand equals the reference seed's strand |
| `inversion_support` | `strand_consistent` / `strand_inconsistent` / `unknown` |

A block read in reverse gene order **with** flipped strands is a true inversion
(`strand_consistent`). Reverse order **without** flipped strands is flagged
`strand_inconsistent` — the region is still classified `conserved_reversed`,
because the class is decided by order, but the flag says the strand evidence does
not corroborate an inversion. Without `--reference-gff` there is nothing to
compare against and the field is `unknown`.

Reversed order is often just a matter of which strand the contig was assembled
on; the viewer's *auto-flip reversed* toggle re-draws such rows left-to-right so
seed columns line up, without changing any classification.

## 7b. Co-orthologs on different contigs: the dispersion axis

A single `status` cannot carry this. "Conserved region, plus one stray paralog on
another contig" and "conserved region, nothing else" are both `conserved` — they
differ in *where the genome's seed orthologs live*, not in what the region looks
like. So there are two orthogonal axes.

`status` (§9) describes the chosen region on its own contig. `dispersion`
describes the genome around it, evaluated top to bottom on the best candidate:

| # | condition | dispersion |
|---|---|---|
| 1 | no occurrence anywhere | `none` |
| 2 | no seed ortholog outside the chosen region | `single_locus` |
| 3 | another candidate with ≥2 seeds overlaps it (Jaccard ≥ 0.5) | `duplicated_locus` |
| 4 | another candidate with ≥2 seeds shares no seed with it | `complementary_loci` |
| 5 | some expected seed exists *only* outside the region | `split_locus` |
| 6 | otherwise (extra copies of seeds already in the region) | `dispersed_copies` |

The viewer draws this directly: each locus becomes its own segment in the same
row, separated by a `╱╱` contig break (with the contig name) or a `···` marker
(with the gene distance) for a distant locus on the same contig. Segments are
laid out sequentially and never concatenated, so the break — not a silent join —
is what the eye lands on.

This separates four situations that used to look identical:

* **assembly fragmentation** — complementary fragments, both abutting contig
  ends (`complementary_loci` + `contig_boundary` / `different_contigs`);
* **dispersed paralogy** — region intact, isolated extra copy (`dispersed_copies`);
* **replicon split** — expected seeds only on the other contig (`split_locus`);
* **duplicated locus** — the neighbourhood present twice (`duplicated_locus`).

Alongside it, every region row carries per-seed copy accounting:

```
seed_copies             A:1/1,B:2/1,C:1/1,D:1/1     genome copies / in-region copies
dispersed_seeds         B                            in the region AND duplicated elsewhere
n_copies_elsewhere      1
contig_seed_partition   c1:{A,B,C,D}|c2:{B}
n_loci                  1                            candidates with >= 2 seeds
union_seed_coverage     4                            distinct seeds found anywhere
```

`dispersed_seeds` closes a real gap: `seeds_on_other_contigs` only ever listed
seeds *missing* from the region, so a seed that was both in the region and
duplicated elsewhere used to be invisible in `regions.tsv`.

## 7c. Ortholog scores as a late tiebreak

With `--score-column` (e.g. fDOG's `FAS_F`) each occurrence carries a confidence,
and each candidate a mean. That mean enters `rank_key` **after** seed count, order
preservation, the cutoff, gap size and intervening genes — deliberately late.

For genuine co-orthologs from a lineage-specific duplication neither copy is
"wrong"; which copy sits in the ancestral neighbourhood is a positional question.
The score only breaks ties that geometry alone would settle alphabetically by
contig name — for instance two identical loci on `c1` and `c2`, where the copies
on `c2` score 0.99 against 0.40.

Separately, a dispersed copy whose score falls more than
`--paralog-score-margin` (default 0.05) below the in-region copy of the same seed
is flagged `likely_paralog` in `links.tsv` and drawn dashed in the viewer.

## 8. Ranking (deterministic)

Candidates are sorted ascending on

```python
(-n_found_seeds,                  # 1. most expected seed genes
  1 if out_of_order else 0,       # 2. expected order preserved
  0 if max_gap_excess <= cutoff else 1,  # 3. satisfies the cutoff
  max_gap_excess,                 # 4. smallest maximum gap beyond the reference
  total_gap_excess,               # 5. fewest genes beyond the reference
  n_duplicate_occurrences,        #    fewest spurious copies
  contig, first_gene_index)       #    stable tiebreak
```

The first candidate wins. Every other candidate is kept — in
`regions_all_candidates.tsv` and in the JSON payload — so ambiguous orthology is
visible rather than discarded.

## 9. Classification ladder

Evaluated top to bottom on the best candidate; first match wins.

| # | condition | status |
|---|---|---|
| 1 | no occurrence anywhere in the genome | `missing` |
| 2 | `max_gap_excess > cutoff` (§5) | `not_syntenic` |
| 3 | out-of-order occurrences present | `rearranged` |
| 4 | all seeds found, orientation forward | `conserved` |
| 5 | all seeds found, orientation reverse | `conserved_reversed` |
| 6 | missing seeds occur on another contig | `different_contigs` |
| 7 | region abuts a contig start/end | `contig_boundary` |
| 8 | otherwise | `partially_conserved` |

```
syntenic     = status ∈ {conserved, conserved_reversed}
passes_cutoff = max_gap_excess <= cutoff   (reported separately, so a looser
                                            definition is one filter away)
```

Note the deliberate ordering: rule 2 before rule 3 means a rearranged region that
also blows the cutoff is reported as `not_syntenic`; rule 3 before rules 4–5
means adjacency alone never earns `conserved`.

## 10. Why the browser can move the cutoff slider

Everything on a `Candidate` is cutoff independent. The cutoff enters in exactly
two places — the third element of `rank_key` and rule 2 of the ladder — and both
read only precomputed primitives (`max_gap_excess`, `total_gap_excess`, `n_out_of_order`,
`n_found_seeds`, `truncated_*`, `seeds_on_other_contigs`, the ghost list, `mean_score`). Those primitives are
exported per candidate, and `classify`, `rank_key` and `dispersion` are
transcribed into ~60 lines of JavaScript in `viewer_template.html`.

Moving the slider therefore re-ranks and re-classifies thousands of genomes in a
few milliseconds with no Python round trip. `tests/test_output.py` compares the
Python and JS implementations of all three over every candidate at every cutoff
from 0 to 10, so the mirror cannot drift silently.

One caveat: `--max-candidates` caps how many alternative candidates reach the
payload, and `dispersion` reads that list. With the default of 8 the browser and
Python agree; a genome with more than 8 candidate loci could differ in the viewer.

## 11. Complexity

Per genome: GFF parse `O(F)` over features, occurrence lookup `O(k)`, clustering
`O(m log m)`, order analysis `O(m log m)`, interval slice `O(w)` — where `m` is
the number of seed orthologs (≤ a few dozen) and `w` the window width. Memory is
bounded: one genome is parsed, analysed and discarded before the next is read, so
the peak footprint is one GFF regardless of how many taxa are in the table.

Rendering is `O(visible rows × genes per row)` — about 40 × 60 boxes per frame —
independent of the total number of taxa.
