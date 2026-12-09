# BPP: bugs to fix (branch `bugfixes`)

Bugs found while auditing the BPP manual against v4.8.7/v4.8.8 (December
2026). Line numbers refer to master at v4.8.8 (`bd832cc`). Each item says how
to reproduce it with the frogs example data in `examples/frogs/`.

## Working on this repository

- Build: `cd src && make CC=gcc` (x86_64), `make -f Makefile.ARM64` (ARM).
  The release builds add `LDFLAGS=-static` on Linux.
- Check the shipped examples with a built binary:
  `bash .github/scripts/test-examples.sh src/bpp examples`
  (runs every `examples/**/*.ctl` with a very short chain; must pass).
- Releases: bump `VERSION_PATCH` in `src/bpp.h`, add a `## [X.Y.Z]` section
  to `ChangeLog.md`, push tag `vX.Y.Z`. `.github/workflows/release.yml`
  builds all six platforms, runs the examples, and creates a draft release.
- The user manual is a separate repository (`bpp/bpp-manual`,
  `bpp-4-manual.md`). It documents the bugs below as known problems in
  v4.8.8; update it when a fix is released.
- `.gitignore` ignores `*.txt` and `*.ctl`; use `git add -f` for new example
  or test files with those extensions.

## Bugs

### 1. A10: MCMC file header describes only the starting delimitation model

- **Where:** `mcmc_printheader()` `src/method.c:1851`, called once at
  `src/method.c:4459`; rows written by `mcmc_logsample()` `src/method.c:2339`.
- **What:** under A10 the header is written before the MCMC starts and lists
  a theta column only for populations that exist in the starting model
  (`theta >= 0`) and a tau column only for resolved nodes. Each sample row
  has the columns of the model the chain is in at that iteration. Header and
  rows have different numbers of columns whenever the chain leaves the
  starting model. Reported by Anna (frogs `A10.bpp.ctl`: header
  `Gen np tree theta:5:K,C,L,H lnL`, rows from model 100 with 4 parameters).
- **Reproduce:** run `examples/frogs/A10.bpp.ctl` with `seed = 1`; the header
  has 5 fields, rows have 14.
- **Suggested fix:** write the header for the fully resolved guide tree and
  in each row print a placeholder (e.g. `NA`) for parameters absent from the
  current model, so the file is rectangular. `delimit_summary()`
  (`src/delimit.c:285`) only reads the first three columns (Gen, np, tree),
  so it is unaffected.

### 2. A10: small fixed seeds always start from the one-species model

- **Where:** `stree_init_tau()` `src/stree.c:1504-1505`.
- **What:** the starting delimitation is chosen as
  `(int)(legacy_rndu() * nmodels)` using the first draw of the LCG. For a
  seed s, the first draw is about (69069 s + 1) / 2^32, i.e. < 0.0004 for
  s <= 20, so the index is always 0 (model `000`). Only `seed = -1` gives
  varied starting models. The manual's advice to start runs from different
  models does not work with small seeds.
- **Reproduce:** run `examples/frogs/A10.bpp.ctl` with `seed = 1` ... `20`;
  every run prints `Starting delimitation: 000`.
- **Suggested fix:** discard some initial draws after seeding (warm up the
  generator), or scramble the user seed before use. Check the effect on
  other first draws too (A11 start uses the same pattern at
  `src/stree.c:1516`).

### 3. `clock = 4`: MCMC file header and rows do not match; summary fails

- **Where:** header `src/method.c:1962-1988` (prints `r:N:label` for every
  node when `opt_clock == BPP_CLOCK_SIMPLE`); rows `src/method.c:2456-2463`
  (no `BPP_CLOCK_SIMPLE` case: prints one value, `nubar` or
  `nui_sum / opt_locus_count`).
- **What:** with 4 species the header has 7 rate columns but each row has
  one rate value (printed as 0.000000). Summarizing fails with
  `ERROR: First record has mismatching number of columns (expected 18)` /
  `Error while reading/summarizing out.mcmc.txt`. Clock 4 is unusable in
  4.8.7/4.8.8.
- **Reproduce:** `examples/frogs/A00.bpp.ctl` plus `clock = 4 10`.
- **Suggested fix:** in `mcmc_logsample()` add a `BPP_CLOCK_SIMPLE` branch
  that prints the per-branch rate for each node, skipping the same mirror
  nodes as the header loop. Also fix the parse-error usage text at
  `src/cfile.c:3071`, which says `clock = 4 a_vbar b_vbar` although the
  parser takes one value (`opt_clock_alpha`).

### 4. `clock = 2`/`3` without the prior keyword crashes

- **Where:** `parse_clock()` `src/cfile.c:814` treats the prior (`dir`/`iid`)
  and branch-rate distribution (`G`/`LN`) as optional; if both are omitted
  `opt_locusrate_prior` stays -1 and `prop_locusrate_nui()` reaches
  `assert(0)` at `src/stree.c:9132`.
- **Reproduce:** `examples/frogs/A00.bpp.ctl` plus `clock = 2 10 100 5`:
  `bpp: stree.c:9132: prop_locusrate_nui: Assertion '0' failed.`
- **Suggested fix:** default the prior to `dir` (as `locusrate` does, see
  `src/cfile.c:994`) or make it required with an error message.

### 5. `geneflow = 1` without `migration` crashes

- **Where:** `src/method.c:5662` (`assert(opt_migration)`).
- **Reproduce:** `examples/frogs/A00.bpp.ctl` plus `geneflow = 1`:
  `cmd_run: Assertion 'opt_migration' failed.`
- **Suggested fix:** check in `check_validity()` (`src/cfile.c`) and fail
  with a message that `geneflow` requires `migration`.

### 6. `--bfdriver` control files all keep the same `jobname`

- **Where:** `cmd_bfdriver()` `src/bfdriver.c:1161`; each generated file
  (`file.1` ... `file.K`) is a copy of the original with
  `BayesFactorBeta = ...` appended (`src/bfdriver.c:1214`).
- **What:** if the K runs are started in the same folder they overwrite
  each other's output files. The manual now tells users to run each in its
  own folder.
- **Suggested fix:** also append `jobname = <original>.b<i>` (a later
  `jobname` line overrides the earlier one), or write each file into its own
  subfolder.

### 7. Simulator segfaults on a malformed date file

- **Where:** `parse_date_mapfile()` `src/parsemap.c:163` prints
  `Invalid entry in <file> (line N)` (`src/parsemap.c:187`) and returns
  NULL; `prepareTipDates()` `src/simulate.c:1504` uses the result without
  checking it (the inference path checks it, `src/method.c:3562`).
- **Reproduce:** the tip-dating simulation control file in the manual
  ("Simulation with tip-dating under the MSC") with a `dates.txt` whose last
  line is not `<population> <age>` (e.g. a stray "```" line): BPP prints
  `Invalid entry in dates.txt (line 11)` and then segfaults.
- **Suggested fix:** in `prepareTipDates()`, call `fatal("Failed to parse
  date file %s", opt_datefile)` when `parse_date_mapfile()` returns NULL,
  as `src/method.c:3562` does.

### 8. `usedata = 2` and migration: inconsistent checks

- **Where:** `src/method.c:3279-3280`.
- **What:** the error message says `usedata = 2` "works with MSC-A00, no gene
  flow, only", but only species-tree estimation and delimitation are
  rejected; `usedata = 2` with `migration` runs. Also, with `usedata = 2`
  the tau and mixing proposals are skipped (`src/method.c:5572-5574`,
  `5600`), so the taus never change from their starting values. Decide
  whether that is intended; if taus should be estimated, the tau proposal
  needs a fixed-gene-tree version.
- **Suggested fix:** either reject migration (as the message says) or
  correct the message; document whether taus are sampled.

### 9. `speciesmodelprior = 2`/`3` accepted under A01

- **Where:** `check_validity()` `src/cfile.c` rejects priors 2 and 3
  (`BPP_SPECIES_PRIOR_SLH`, `BPP_SPECIES_PRIOR_SUNIFORM`) only for
  `METHOD_10`.
- **What:** these priors are defined for A11 (Yang and Rannala 2014). Under
  A01 they are accepted silently. Decide whether A01 should reject them as
  A10 does.

### 10. Stale `thetaprior` error message

- **Where:** `src/cfile.c:3268`.
- **What:** the usage text still offers `thetaprior = beta p q min max`,
  which was removed in v4.8.0.
- **Suggested fix:** remove that line from the message.

### 11. Progress display can exceed 100%

- **Where:** `src/method.c:6017` and `6027`:
  `(i + 1.499) / printk * 100.` with `printk = sampfreq * nsample`.
- **What:** on the last iteration this is above 100% when `printk` is small
  (e.g. `nsample = 20, sampfreq = 1` shows `102%`).
- **Suggested fix:** cap at 100, or use `(i + 1.0)`.

## Already fixed

- v4.8.8: shipped example control files used the `finetune` syntax removed
  in v4.8.1, so v4.8.7 rejected all examples except yu2001.
