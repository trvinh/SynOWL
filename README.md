# SynOWL

**Orthologous Window Locator** — gene-level synteny of a seed-gene window across
many taxa, with an interactive browser viewer and a local no-upload GUI.

Given an ordered window of neighbouring seed genes in a reference genome and an
ortholog table, SynOWL locates the orthologous window in every other genome and
judges how well it held together — judged on **the number of genes
separating consecutive seed orthologs, beyond what the reference itself has
between the same two seeds**, never on base-pair distance — and
renders the complete gene interval, context genes included, as one row per
genome.

The core is **pure standard library**. No pandas, no R, no Shiny.

---

## Install

```bash
pip install synowl
```

Python >= 3.9 and **nothing else** — the core imports only the standard library,
so there is no dependency tree to resolve and no compiler to invoke.

From a checkout instead:

```bash
git clone https://github.com/trvinh/SynOWL.git
cd SynOWL
pip install -e .                       # editable
# or no install at all:
export PYTHONPATH=$PWD/src
```

Optional extras:

```bash
pip install "synowl[parquet]"          # --parquet output (pyarrow)
pip install -e ".[dev]"                # pytest, build, twine
```

`node` is used by one test to syntax-check the viewer's JavaScript; without it
that test falls back to a weaker check rather than failing.

Installing puts a `synowl` command on your PATH. `python3 -m synowl` is
equivalent, and is what to use if the scripts directory is not on your PATH.

The demonstration dataset lives in the repository, not in the wheel, so the
quick start below needs a clone. Everything else works from the PyPI install.

## The app (no command line, no uploads)

```bash
python3 -m synowl app
```

Starts a server on `127.0.0.1:8770` and opens a browser. You **point at files
where they already are** — nothing is uploaded, nothing is copied, and nothing is
written to disk until you press *Save results*.

* **A menu on the left: *Input* and *Viewer*.** *Input* lists its four steps
  (*Data*, *Neighbourhood*, *Reference*, *Settings*) with a tick once each is
  complete; *Viewer* opens once a run has finished, and *Save results* and *CLI
  command* join the menu then.
* **Four numbered steps, one card each.** Only the inputs that apply to your
  choices are visible (a GFF folder *or* a map file; a seed list, a regions file
  *or* one gene plus a window). Above the cards, three rings count the genomes
  matched to a GFF, the seeds and the reference candidates as soon as the files
  are read; beside them a checklist and a *READY* / *INCOMPLETE* badge say what
  is still missing before **Run**.
* **A missing assembly prefix fixes itself.** A raw fDOG `.phyloprofile` names
  assemblies by bare number. When one prefix makes every genome match a GFF
  file, the app fills it in and says so; when only some match, it suggests the
  prefix instead. The anchor-gene list is filled from the ortholog table either
  way.
* **Path fields with a built-in file browser.** The server reads your own
  filesystem, so pointing at a folder of several hundred GFFs costs nothing —
  nothing is copied or uploaded.
* **A reference dropdown that knows something.** As soon as the data and seeds
  are set, every GFF is parsed once and the assemblies are ranked as reference
  candidates, best first and preselected. Each entry is named the way your input
  names it — `tax01_conserved · ASM01`, taxon id first because one taxon usually
  has many assemblies — and nothing else; the reason for the pick goes in the
  line underneath:

  ```
  Best candidate: tax01_conserved · ASM01  —  4/4 seeds · 1 contig · span 4 genes
  ```

  Candidates are scored through the ortholog table, not by looking for the seed
  ids in each file, so an assembly that carries the whole locus under its own
  gene ids ranks where it belongs.

  Every assembly the tool read from the GFF map or folder is in the list, in
  input order, so you can override the suggestion; picking one swaps the line to
  `Selected: … — …`. GFFs sitting beside the data but absent from the ortholog
  table are scanned too and grouped separately, where they can never outrank a
  mapped assembly on equal seed counts. *Browse…* takes any file you like.
* **Seeds from a list, or from one gene.** *Seeds from* switches the input between
  a seed list (a file, a paste, or a regions file) and **one seed gene + a window
  around it** — an anchor picked from a dropdown of every seed your ortholog
  table contains, a number, and what that number counts. A line under it spells
  out the window before you spend a run on it.
* **Reference label** defaults to the taxon id of whichever reference you pick,
  switchable to the assembly id or to anything you type.
* **`?` next to a parameter** explains what it does and whether it needs a re-run.
* **Run opens the viewer in place.** Same viewer, same code — the
  app splices the identical template rather than keeping a second copy.
  *Input* and *Viewer* in the menu move between the two without recomputing anything,
  and the viewer keeps its zoom, filters and selection while you are away.
* **Re-running is near-instant.** Parsed GFFs are cached between runs, and
  parsing is the expensive step, so changing the reference, cutoff or region
  costs a few hundred milliseconds.
* **Save results…** writes exactly the files the CLI writes, into a folder you
  choose. **CLI command** shows the equivalent invocation, so a GUI run stays
  reproducible and can go into a methods section.

Bound to loopback only: the path fields read any file you can read, which is
fine when the server *is* you and unacceptable otherwise. `--root DIR` confines
the file browser; use an SSH tunnel rather than `--host`.

```
python3 -m synowl app [--port 8770] [--no-browser] [--root DIR] [--cache-genes N]
```

The app is for exploring; the standalone `viewer.html` it saves is for sharing —
mail it to someone who has none of the inputs and it still works.

## Quick start

The repository ships a 17-genome demonstration dataset at `input/synthetic/`,
so everything below runs with no data of your own. Clone, then:

```bash
synowl run \
    --orthologs       input/synthetic/orthologs.tsv \
    --gff-map         input/synthetic/taxa_gff.tsv \
    --reference-gff   input/synthetic/reference.gff3 \
    --reference-id    ref_species \
    --reference-seeds input/synthetic/seeds.txt \
    --distance-cutoff 3 \
    --flank 1 \
    --score-column    FAS_F \
    --output          results

open results/viewer.html               # a single self-contained HTML file
```

The 17 genomes cover every edge case, documented in
`input/synthetic/CASES.md`.

The same data is written twice, so both input shapes can be tried: a plain
`orthologs.tsv` with an `assembly_id` column, and `orthologs.phyloprofile` in
fDOG shape, where the assembly is folded into the composite ortholog id
(`A|SYNTH@tax01_conserved@01|tax01_conserved_A1|1`). Swap one for the other and
add `--assembly-prefix ASM` — the output is byte-identical.

They carry **two** clusters, because a tight one cannot demonstrate a window.
`A B C D` on `c1` is the tight one above. `w1 … w8` on `cw` is sparse and
unevenly spaced, with genes that have no orthologs sitting between the seeds —
which is the only arrangement in which the two window units are different
questions. The second cluster is deliberately *not* lettered `E … L`: it is a
different contig, and no window around `D` reaches it at any size.

```bash
synowl run \
    --orthologs     input/synthetic/orthologs.tsv \
    --gff-map       input/synthetic/taxa_gff.tsv \
    --reference-gff input/synthetic/gff/ASM01.gff3 \
    --reference-id  tax01_conserved \
    --window-seed w4 --window-size 2 \
    --flank 1 --output results/window

#   --window-size 2                     -> w2 w3 w4 w5 w6  (5 seeds over 9 genes)
#   --window-size 2 --window-unit genes -> w3 w4           (2 seeds over 3 genes)
#   --window-size 1 --window-unit genes -> w4 alone        (no order to judge)
```

## Input

### Ortholog table (required)

Tab-delimited, three or four columns. A header is auto-detected; `geneID`,
`ncbiID`, `orthoID`, `assembly` are recognised alongside `seed_id`, `taxon_id`,
`ortholog_id`, `assembly_id`. Use `--columns` to name them explicitly.

```
seed_id	taxon_id	ortholog_id	assembly_id
A	tax1	A1	ass1
B	tax1	B1	ass1
A	tax1	A2	ass2        ← one-to-many orthology is fully supported
```

#### A `.phyloprofile` has no assembly column — and does not need one

fDOG writes five columns and no assembly anywhere:

```
geneID          ncbiID      orthoID                                              FAS_F  FAS_B
WP_000123456.1  ncbi562     WP_000123456.1|ESCCO@562@000005845|WP_000123456.1|1   1.0    1.0
```

The assembly is **inside the composite ortholog id**, which is built as
`<seed>|<abbrev>@<taxon>@<assembly number>|<ortholog>|<copy>`. SynOWL splits it
apart automatically:

```
WP_000123456.1|ESCCO@562@000005845|WP_000123456.1|1
                     │       │
                     │       └─ assembly number  000005845
                     └───────── taxon            562
      →  ortholog WP_000123456.1, assembly 000005845
```

What is left is a *number*, not a file name: the accession in `gff_dir` is
`GCF_000005845.2.gff`. Two mechanisms close that gap:

* **`--assembly-prefix GCF_`** puts the prefix back → `GCF_000005845`;
* the resolver then falls back to a **version-agnostic glob**, so
  `GCF_000005845` finds `GCF_000005845.2.gff` (or `.1`) without you knowing
  which version is on disk.

The analysis unit is `(taxon, assembly)`, so once the assembly is recovered the
profile behaves exactly like a four-column table. It is the same data:

```bash
# these two produce byte-identical output
--orthologs orthologs.tsv          --gff-map taxa_gff.tsv
--orthologs orthologs.phyloprofile --gff-map taxa_gff.tsv --assembly-prefix ASM
```

**Forget the prefix and the run still succeeds** — which used to be the nastier
outcome. The table then says assembly `000005845` while the GFF map says
`GCF_000005845.2`, and only the *taxon* matches, so one assembly arrives twice
under two spellings. SynOWL now collapses those and tells you why:

```
[2/5] genomes: 17 with a GFF, 16 unresolved
      ! 16 genome(s) skipped: the ortholog table and the GFF source name the same
        assembly differently ('01' vs 'ASM01'). Set --assembly-prefix 'ASM' to join them up.
```

Rows whose ortholog id is `fdogMA`, `NA`, `.` or empty are skipped.

### GFF files (required)

Either an explicit map

```
taxon_id	gff_file	assembly_id
tax1	/path/to/tax1.gff3	ass1
```

passed as `--gff-map`, or a directory:

```bash
--gff-dir gff_dir --gff-pattern "{assembly}.gff"
```

`{assembly}` and `{taxon}` expand; if the exact name is absent the resolver falls
back to a version-agnostic glob, so `GCF_000005845` finds `GCF_000005845.2.gff`
or `.1.gff`. `.gz` files are read directly.

Which attribute carries the identifier differs between GFFs, so it is
configurable:

```bash
--id-attributes protein_id,locus_tag,ID,gene_id,Name,Parent   # default, in priority order
--feature-types CDS                                           # default (falls back to gene)
```

The first key present becomes the gene's displayed id; **all** values of **all**
listed keys become lookup aliases, so the table can refer to any of them.

### Reference neighbourhood (required)

`--reference-seeds` takes **either a file or an inline list** — a value that
exists on disk is read as a file, otherwise it is split as a list. Use
`--reference-seeds-file` to force the file reading.

```bash
--reference-seeds seeds.txt        # one seed per line  (recommended)
--reference-seeds A,B,C,D          # or inline, for short lists
```

```
# seeds.txt — the order in this file IS the reference order
# an optional second column is the short label drawn in the gene boxes
WP_000123456.1    pilA
WP_000234567.1    pilB
WP_000345678.1    pilC
```

Blank lines, `#` comments, a header line and repeated seeds are all tolerated.
The order is never inferred from the ortholog table. It *is* superseded by the
reference genome when you name one — see below.

For several neighbourhoods at once:

```bash
--regions regions.tsv              # region_id <TAB> A,B,C,D
```

### …or one seed gene and a window around it

When you know the gene you care about but not yet the cluster around it, name
that one seed and let the reference supply its neighbours:

```bash
--window-seed WP_000234567.1 --window-size 3        # pilB, 3 neighbours each side
```

What `--window-size` counts is the whole question, so it is a choice:

| `--window-unit` | counts | yields |
| --- | --- | --- |
| `seeds` *(default)* | neighbouring genes **that have orthologs in the input ortholog table** | always 2N+1 usable seeds, however far apart they sit |
| `genes` | physical neighbours on the reference contig | whichever of them are in the table — possibly one, possibly none |

Counting seeds is almost always what you want: a gene with no orthologs cannot
be compared across genomes, so counting it buys nothing, and the genes in
between still appear as grey context. Counting genes is the literal reading of
"n genes upstream and downstream" and answers a different, narrower question —
*what is physically next to this gene, and how much of it can I trace?* It may
come back with fewer than two seeds, which is a real answer about the
neighbourhood, though with fewer than two there is no gene order to judge and
the run says so.

Either way the window is read off the **reference genome**, so `--reference-gff`
is required: upstream and downstream are positions in a genome, and without one
there is nowhere to count. The anchor is matched through the ortholog table, so
it does not have to be a gene id the reference file itself uses. If the anchor
has several copies, the window opens on the copy whose contig carries the most
other seeds.

A window is counted **along one contig** — the one its anchor sits on. It never
crosses to another, at any size: there is no gene-order distance between two
contigs to count. A cluster split across contigs therefore needs an anchor on
each, and the split itself shows up as `different_contigs` in the result.

Gene boxes in the viewer are small, so long accessions are labelled by their
rank in the reference order by default. The seed file's second column — or a
separate `--seed-labels FILE` (`seed_id<TAB>short_label`) — puts real gene
symbols in the boxes instead; the full identifier always stays in the tooltip
and the info panel.

### The reference is a genome, not a legend

`--reference-gff` attaches real coordinates and strands to the seeds. When that
GFF is one of the assemblies being analysed — the usual case, and what the app's
dropdown gives you — the reference stops being an idealised row of boxes and
becomes the frame everything else is read against:

* **Seed order comes from the reference.** It is located through the ortholog
  table like any other genome (an assembly almost never carries the seed ids
  themselves), and the winning locus dictates the order: ascending gene index
  along its contig. Pick a genome whose locus runs the other way and every other
  genome flips from `conserved` to `conserved_reversed` — which is the honest
  answer, since "reversed" only ever meant "reversed relative to the reference".
  The reference band says so: *seed order from the reference (reversed)*.
* **The genes in between are shown.** The reference line carries its real
  neighbourhood — anchors plus the genes between them, plus `--flank` on each
  side — not four adjacent boxes.
* **The reference is not also a row.** Comparing a genome with itself only
  restates the reference line, so that row is dropped from the viewer and from
  the tables.

`--keep-seed-order` keeps the order from your seed file, `--keep-reference-row`
puts the row back. `--infer-seed-order-from-reference` remains for the narrower
case where the reference GFF carries the seed ids themselves and there is no
ortholog table entry for it.

## How gaps are judged: always against the reference

A gap is the number of genes between two neighbouring seed orthologs. SynOWL
does not hold that number against the cutoff directly. It first subtracts the
number of genes the **reference** has between the same two seeds, and only what
is left, the *gap excess*, counts:

```
excess = max(0, gap in this genome - gap between the same two seeds in the reference)
syntenic only if every excess <= --distance-cutoff
```

So the cutoff answers *how many genes may a genome have in addition to the
reference layout*, not *how many genes may sit between two seeds*. That matters
whenever the seeds are not adjacent in the reference, which in a real cluster
is the normal case. The demo's sparse `w1 … w8` cluster shows it. Reference
`ASM01`, cutoff 3, default candidate gap:

| genome | raw `max_gap` | `max_gap_excess` | status (default) | status with `--absolute-gaps` |
| --- | --- | --- | --- | --- |
| `tax05_reversed` (same spacing as the reference) | 4 | 0 | `conserved_reversed` | `not_syntenic` |
| `tax13_tandem_dup` | 4 | 0 | `conserved` | `not_syntenic` |
| `tax02_inserted` (two extra genes) | 4 | 2 | `conserved` | `not_syntenic` |
| `tax03_cutoff` (eight extra genes) | 9 | 8 | `not_syntenic` | `not_syntenic` |

Read in absolute genes, a genome that is a perfect copy of the reference fails,
and so does the reference compared with itself. Read against the reference, only
genuinely inserted genes count.

The rules in full:

* the reference gap is counted the same way as any gap: `|index_a - index_b| - 1`
  along the reference contig;
* a genome **tighter** than the reference is not penalised: the excess never
  goes below 0;
* a seed missing from a genome costs nothing: the reference gap across it spans
  the missing seed too;
* where the reference cannot say (no `--reference-gff`, a seed the reference
  does not carry, two seeds on different reference contigs, two copies of one
  seed) the reference gap is 0 and the raw gap counts in full;
* the candidate gap (`--max-candidate-gap`) reads the excess as well, so a
  locus laid out like the reference is never split into pieces;
* `--absolute-gaps` turns all of this off and counts every gene.

`regions.tsv` reports all three: `gaps` (raw), `reference_gaps`, and
`gap_excess` / `max_gap_excess` / `total_gap_excess`. The viewer's tooltips show
`max gap 4 (+0 vs reference)`.

## The three numbers

`--distance-cutoff`, `--max-candidate-gap` and `--flank` are easy to confuse,
so here they are on one worked example. A reference of `A B C D` (adjacent, so
every reference gap is 0 and the gap excess equals the raw gap) and one genome
arranged like this:

```
index   0  1  2  3  4  5  6  7  8  9 10 11 12 13 14 15 16 17 18 19 20 21
gene    .  .  .  .  A  .  .  B  C  .  .  .  .  .  .  .  .  D  .  .  .  .
                   └──2──┘  └0┘  └──────────8──────────┘
```

All four seeds, right order, gaps of **2, 0, 8** — so `max_gap = 8`.

| | the question it answers | when it acts |
| --- | --- | --- |
| **Max candidate gap** | *Is this one neighbourhood, or two?* | forms the regions |
| **Distance cutoff** | *Is this neighbourhood syntenic?* | judges a region once formed |
| **Flank** | *How much around it do I want to see?* | drawing only |

Running the above, one knob at a time:

| run | seeds found | gaps | max_gap | status |
| --- | --- | --- | --- | --- |
| cutoff 3, cand-gap 10 | `A,B,C,D` 4/4 | 2,0,8 | 8 | `not_syntenic` |
| cutoff 8, cand-gap 10 | `A,B,C,D` 4/4 | 2,0,8 | 8 | **`conserved`** |
| cutoff 1, cand-gap 10 | `A,B,C,D` 4/4 | 2,0,8 | 8 | `not_syntenic` |
| cutoff 3, cand-gap **5** | `A,B,C` 3/4 | 2,0 | 2 | `partially_conserved` |
| cutoff 8, cand-gap **5** | `A,B,C` 3/4 | 2,0 | 2 | `partially_conserved` |

**The cutoff never changes the region**, only the verdict on it — which is why
the viewer can re-apply it live, client-side, with no re-run.

**The candidate gap changes the region itself.** At 5, the eight-gene run
between `C` and `D` is too long to be one neighbourhood, so `D` is split off
into a second locus and the winning region keeps three seeds. Compare the last
two rows: raising the cutoff to 8 cannot bring `D` back, because `D` was never
in the region — the split happened earlier. That is also why the viewer's slider
has a ceiling, printed in its footer as `candidates clustered at gap ≤ N`.

**Flank changes neither.** `--flank 3` on this genome gives the identical
`conserved / max_gap 8 / gaps 2,0,8`, and draws three grey genes beyond each
end so the row does not stop dead on `A` and `D`. It does add rows to
`genes.tsv` (14 → 20 here) and is clipped at contig ends.

### Choosing a candidate gap

Left empty, it is `max(10, 3 × cutoff)` — shown as **auto** in the app, and
recomputed whenever the cutoff changes. The `3 ×` keeps the two from
contradicting each other (a region must be able to *hold* a gap as large as you
accept), and the floor of 10 stops a strict cutoff from shattering every genome
into fragments.

It is a generic default, not a reading of your data: it assumes a compact
cluster. For a spread-out one it is wrong. On the demo's sparse `w1 … w8`
cluster (`--reference-seeds w1,w2,w3,w4,w5,w6,w7,w8`, reference `ASM01`),
tightening it below the default costs you seeds:

| `--max-candidate-gap` | mean seeds in the winning region | mean loci per genome |
| --- | --- | --- |
| 3 | 7.1 / 8 | 1.42 |
| 5 | 7.1 / 8 | 1.42 |
| 10 (auto) | 7.4 / 8 | 1.17 |
| 40 | 7.4 / 8 | 1.17 |

Because the candidate gap reads the gap *excess*, the reference's own spacing
never splits a locus; only genes beyond it do. With `--absolute-gaps` the same
cluster loses more (6.2 / 8 seeds at gap 3), and widening the gap can make the
*status* look **worse**: `tax02_inserted` goes from `partially_conserved`
(7/8 seeds, `max_gap 3`) at gap 3 to `not_syntenic` (8/8 seeds, `max_gap 4`) at
gap 5. The second is the honest answer for that reading: the tidy region was
tidy only because a seed had been dropped out of it.

The opposite failure is real too. `tax08_multi_ortholog` carries the `A B C D`
cluster twice, 25 genes apart:

| `--max-candidate-gap` | observed order | max_gap | duplicates | status |
| --- | --- | --- | --- | --- |
| 10 | `A,B,C,D` | 0 | 0 | `conserved` |
| 40 | `A,B,A,B,C,D` | 25 | 2 | `not_syntenic` |

At 40 the two copies are welded into one region with a meaningless internal gap
and phantom duplicate seeds.

So: **if genomes you expect to be intact come back with few seeds and several
loci, it is too tight; if regions come back with implausible internal gaps and
repeated seeds, it is too loose.** Keep it above the cutoff either way, and
leave it generous if you plan to explore cutoffs with the viewer's slider.

## Output

```
results/
    regions.tsv                    one row per genome: the best candidate region
    regions_all_candidates.tsv     every candidate, so ambiguity stays visible
    genes.tsv                      one row per gene drawn, in observed order
    links.tsv                      seed ↔ ortholog links for highlighting
    synteny.json                   compact payload for the viewer
    unresolved_genomes.tsv         genomes in the table with no GFF (if any)
    viewer.html                    self-contained interactive viewer
```

`regions.tsv` carries `anchor_start_seed/ortholog`, `anchor_end_seed/ortholog`,
`contig`, `n_expected_seeds`, `n_found_seeds`, `observed_order`, `expected_order`,
`orientation`, `strand_concordance`, `inversion_support`, `max_gap`, `gaps`,
`reference_gaps`, `gap_excess`, `max_gap_excess`, `total_gap_excess`,
`total_intervening_genes`, `n_intervening_genes`, `n_out_of_order`,
`n_duplicate_orthologs`, `same_contig`, `truncated_start/end`,
`seeds_on_other_contigs`, `missing_seeds`, `passes_cutoff`, `syntenic`, `status`.

Statuses: `conserved`, `conserved_reversed`, `rearranged`, `partially_conserved`,
`contig_boundary`, `different_contigs`, `not_syntenic`, `missing`.
`syntenic = TRUE` only for `conserved` and `conserved_reversed`; `passes_cutoff`
is reported separately if you want a looser definition.

### Two axes, not one

`status` says what the chosen region looks like *on its own contig*. A second,
orthogonal column, `dispersion`, says whether that region is the whole story —
because "conserved plus one stray paralog on another contig" and "conserved,
nothing else" are both `conserved`:

| dispersion | meaning |
|---|---|
| `single_locus` | every seed ortholog of this genome is inside the region |
| `dispersed_copies` | region intact, extra copies of in-region seeds elsewhere |
| `split_locus` | some expected seed exists *only* outside the region |
| `complementary_loci` | a second locus with ≥2 seeds sharing none with this one |
| `duplicated_locus` | a second locus overlapping this one (Jaccard ≥ 0.5) |
| `none` | no seed ortholog anywhere |

with per-seed copy accounting alongside it:

```
seed_copies             A:1/1,B:2/1,C:1/1,D:1/1    genome copies / in-region copies
dispersed_seeds         B                           in the region AND duplicated elsewhere
n_copies_elsewhere      1
contig_seed_partition   c1:{A,B,C,D}|c2:{B}
n_loci                  1
union_seed_coverage     4
```

`links.tsv` tags every occurrence with `copy_class` (`in_region` /
`dispersed_same_contig` / `dispersed_other_contig`), its `score`, the delta
against the in-region copy of the same seed, and `likely_paralog`.

### Ortholog scores

`--score-column FAS_F` (any numeric column) makes the mean ortholog score a
**late** tiebreak in the ranking — after seed count, order, cutoff, gap size and
intervening genes. For real co-orthologs neither copy is "wrong", so geometry
decides first; the score only settles ties that would otherwise fall to
alphabetical contig order. It also flags dispersed copies scoring more than
`--paralog-score-margin` (default 0.05) below the in-region copy.

## The viewer

The same viewer serves both the local app and the standalone export.
`viewer.html` is one file with no external assets — open it from disk, mail it,
put it on a share. One `<canvas>` with virtualised rows keeps it responsive with
several thousand taxa and 5–30 seeds per neighbourhood.

* **Reference row** pinned at the top; one row per genome below.
* **Genes as strand arrows** at fixed pitch — the picture is about gene *order*,
  not genome scale. Seed orthologs are coloured per seed, context genes grey.
* **Ortholog connectors** chain down between vertically adjacent rows (one line
  from the reference to each of 5 000 rows would be unreadable). Hovering a seed
  lights that family and its whole connector chain across every visible row and
  dims everything else. Context genes never trigger family highlighting.
* **Tooltips** on every gene: seed, ortholog, taxon, contig, start, end, strand,
  product, plus the region summary for seed orthologs.
* **Distance cutoff** slider re-classifies everything live, client side — the
  same ladder the Python engine uses (see `docs/ALGORITHM.md` §10). Capped at
  `--max-candidate-gap`.
* **Filters**: free-text search over taxon/assembly, clickable status pills,
  sort by status / taxon / seeds found / max gap.
* **Display toggles**: context genes, labels, connectors, auto-flip reversed
  blocks, zoom (gene pitch), and row alignment — *reference column* puts each
  row's earliest present seed in that seed's own reference column (literal
  vertical correspondence), *left edge* starts every row flush left.
* **Every locus inline.** A genome whose seed orthologs sit in more than one
  place is drawn as several segments in the *same* row: the chosen region first,
  then each other locus after an explicit break —

  ```
  A  B  C  ──╱╱ c2──  D              seeds split over two contigs
  A  B  C  D  ──···  A  B            a distant second locus on the same contig
  ```

  `╱╱` plus the contig name marks a contig break, `···` plus a gene count marks a
  distant locus on the same contig. Segments are never concatenated — the gap and
  the marker are the point. Seeds outside the chosen region carry a dashed
  outline; hovering a seed lights the whole family across regions and loci alike.
  Toggle with *other loci inline*, filter by dispersion class; the gutter marks
  non-single loci with `+` / `⇄` / `∪` / `⧉`.
* **Click a gene to select it.** The seed family highlight works exactly as
  before, and a docked info panel opens with that one gene's details — **gene id,
  assembly, contig and taxon are clickable links** (NCBI by default). Context
  genes are selectable but never pin a family; clicking the same gene again, the
  panel's `×`, `esc`, or clicking empty space clears the selection.
* **Export table** writes the currently visible rows as TSV.
* Drag or shift+wheel to pan.

Link targets are templates with an `{id}` placeholder, so they can point
anywhere:

```bash
--link-protein  "https://www.ncbi.nlm.nih.gov/protein/{id}"
--link-assembly "https://www.ncbi.nlm.nih.gov/datasets/genome/{id}/"
--link-contig   "https://www.ncbi.nlm.nih.gov/nuccore/{id}"
--link-taxon    "https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id={id}"
--link-search   "https://www.ncbi.nlm.nih.gov/search/all/?term={id}"
--no-links      # disable them all
```

A taxon id keeps only its trailing number, so `ncbi562` links to taxon `562`.
Assembly accessions are taken from the resolved GFF file name, so a table that
only carries `GCF_000005845` still links to the versioned `GCF_000005845.2`.

For very large payloads, `--viewer-mode external` keeps the HTML tiny and loads
`synteny.json` over HTTP:

```bash
python3 -m synowl run ... --viewer-mode external -o results/
python3 -m synowl serve results/          # http://127.0.0.1:8765/viewer.html
```

## Command line

```
python3 -m synowl run
  --orthologs FILE            seed/taxon/ortholog[/assembly] table
  --columns A,B,C,D           explicit column names (optional)
  [--score-column FAS_F] [--assembly-prefix GCF_]
  --gff-map FILE | --gff-dir DIR [--gff-pattern "{assembly}.gff"]
  --reference-gff FILE        [--reference-id NAME]
  --reference-seeds FILE|A,B,C,D | --reference-seeds-file FILE | --regions FILE
      | --window-seed SEED [--window-size N] [--window-unit seeds|genes]
  [--keep-seed-order] [--keep-reference-row]
  [--seed-labels FILE] [--infer-seed-order-from-reference]
  [--id-attributes protein_id,locus_tag,ID,...]
  [--feature-types CDS]
  [--distance-cutoff 3] [--max-candidate-gap N|auto] [--absolute-gaps] [--flank 0]
  [--paralog-score-margin 0.05] [--max-ghosts 12]
  [--max-interval-genes 400] [--max-candidates 8]
  [--output results] [--title STR] [--viewer-mode inline|external|none]
  [--parquet] [--limit-genomes N] [--quiet]
  [--link-protein URL] [--link-assembly URL] [--link-contig URL]
  [--link-taxon URL] [--link-search URL] [--no-links]

python3 -m synowl serve results/ [--port 8765] [--no-browser]
```

Installed as a console script, `synowl run ...` works too.

## Tests

```bash
PYTHONPATH=src:scripts:tests python3 -m unittest discover -s tests -t tests
# or
PYTHONPATH=src:scripts python3 -m pytest tests -q
```

191 tests, all running against the generated demo dataset — no external data
needed. They cover GFF parsing, the ortholog reader (both table shapes), the
seed-list reader, seed windows in both units, reference anchoring, every edge
case in `CASES.md`, the dispersion axis, seed-copy accounting, score
tiebreaking, the output tables, the local app (browse, scan ranking, run, save,
HTTP round trip, and a `node --check` guard that the app and viewer scripts
never redeclare a name), and a Python↔JavaScript equivalence check of the
classifier, the ranking key and the dispersion ladder over every candidate at
every cutoff from 0 to 10.

## Building a release

```bash
pip install -e ".[dev]"
python -m build                  # -> dist/*.whl and dist/*.tar.gz
twine check dist/*
```

### The version lives in one file

`src/synowl/_version.py` is the only place a version number is defined.
`synowl.__version__` re-exports it and `pyproject.toml` reads it through
`[tool.setuptools.dynamic]`, so the packaging metadata never states one of its
own.

Three files are not Python and cannot import it — `CITATION.cff`, the README's
BibTeX block, and `CHANGELOG.md`. One command rewrites all of them:

```bash
python3 scripts/bump_version.py 0.2.0     # set it everywhere
python3 scripts/bump_version.py --check   # verify they agree
python3 scripts/bump_version.py           # print the current version, then check
```

`--check` runs as part of the test suite, so a hand-edit that updates only some
of them fails rather than shipping.

### Package data

The two HTML templates are read at run time, which is why
`[tool.setuptools.package-data]` lists them — a wheel built without them
installs cleanly and then fails on the first render.

## Project layout

```
SynOWL/
├── pyproject.toml               packaging metadata (PEP 621)
├── LICENSE  CHANGELOG.md  CITATION.cff  MANIFEST.in
├── README.md
├── docs/ALGORITHM.md            the algorithm, in detail
├── input/synthetic/             the demo dataset the tests and docs use
├── scripts/bump_version.py      set the version everywhere it is written
├── src/synowl/
│   ├── models.py                Gene, Genome, Occurrence, Candidate, statuses
│   ├── gff_parser.py            tolerant GFF3 reader, configurable id attributes
│   ├── parser.py                ortholog table + reference region
│   ├── synteny.py               candidates, LIS/LDS order analysis, ranking, ladder
│   ├── output.py                TSV tables + compact JSON payload
│   ├── visualization.py         viewer renderer + local server
│   ├── viewer_template.html     the canvas viewer
│   ├── pipeline.py              orchestration, parse cache, progress
│   ├── webapp.py                the local no-upload app (stdlib http.server)
│   ├── app_template.html        setup screen + file browser, splices the viewer
│   ├── _version.py              the one place the version is defined
│   └── app.py                   CLI
└── tests/
```

See `docs/ALGORITHM.md` for the algorithm: candidate construction, how one-to-many
orthology is resolved without combinatorial explosion, LIS/LDS orientation
detection, the strand-vs-order distinction, contig handling, the ranking key and
the classification ladder.

## Issues and contributions

Bug reports and feature requests: <https://github.com/trvinh/SynOWL/issues>.

A report is most useful with the command you ran, the first few lines of your
ortholog table, and one of the GFF files involved — most problems turn out to be
identifier mismatches between the two, and those are hard to guess at.

## Citation

If SynOWL is useful in your work, please cite it. The repository carries a
[`CITATION.cff`](CITATION.cff), which GitHub turns into a *Cite this repository*
button and which `cffconvert` renders as BibTeX:

```bibtex
@software{tran_synowl,
  author  = {Tran, Vinh},
  title   = {{SynOWL: Orthologous Window Locator for gene-level synteny analysis}},
  version = {0.0.1},
  license = {MIT},
  url     = {https://github.com/trvinh/SynOWL}
}
```

## License

MIT — see [LICENSE](LICENSE).
