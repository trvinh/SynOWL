# Changelog

All notable changes to this project are documented here.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and the project uses [semantic versioning](https://semver.org/).

## [0.0.1] - unreleased

First packaged release. Beta: the interfaces may still change.

### Added
- Gene-order synteny analysis of a seed-gene neighbourhood across many genomes,
  judged on the number of genes between consecutive seed orthologs beyond the
  number the reference has between the same two seeds (`--absolute-gaps` counts
  every gene instead).
- Eight-status classification plus an orthogonal dispersion axis.
- One-to-many orthology resolved by contig-local clustering and deterministic
  candidate ranking.
- Seed input as a list, a regions file, or one anchor seed and a window around
  it (`--window-seed`), counted in seeds or in genes.
- The reference genome sets seed order, reading direction and the genes drawn
  between the seeds.
- Interactive self-contained HTML viewer with a live distance-cutoff slider.
- Local no-upload web app (`synowl app`): a left menu with *Input* and
  *Viewer*, four step cards, live counts once the files are read, and an
  assembly prefix filled in by itself when it makes every genome match.
- A 17-genome demonstration dataset in `input/synthetic/`, covering every
  edge case the classifier distinguishes.

[0.0.1]: https://github.com/trvinh/SynOWL/releases/tag/v0.0.1
