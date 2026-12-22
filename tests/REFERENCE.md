# Reference vectors

Frozen outputs of CRISPR-HAWK's eight on-target scores, captured from the
environments that still run them, for issue #13. They exist so that the ports in
v0.4.0 and v0.5.0 have something to be right or wrong against.

**These values cannot be regenerated.** Read [Why this is one-way](#why-this-is-one-way)
before treating a disagreement as a problem with the vectors.

## The files

Everything lives in `tests/data/reference/`. Row keys are `ref_id`, a digest of
the guide's stable fields — not `Guide.guide_id`, which embeds a haplotype id.

| File | Holds | Produced by |
| --- | --- | --- |
| `models.sha256` | sha256 of 50 model artefacts, 45 of them read at inference | `tests/reference/fingerprint_models.py` |
| `guides.tsv` | 3,570 guides, 20 columns, six search configurations | `tests/reference/guides.py` |
| `scores_cas9.tsv` | Azimuth, RS3, PLM-CRISPR, CFD-on over 3,243 Cas9 guides | `tests/reference/capture_scores.py` |
| `scores_elevationon.tsv` | Elevation-on over the 2,780 guides past its gate | `tests/reference/capture_scores.py` |
| `scores_cpf1.tsv` | DeepCpf1 over 327 Cas12a guides | `tests/reference/capture_scores.py` |
| `scores_crispron.tsv` | CRISPRon and its five energy features, 1,362 guides | `tests/reference/capture_crispron.py` |
| `scores_sgdesigner.tsv` | sgDesigner, its probability and both layer means, 1,362 guides | `tests/reference/capture_sgdesigner.py` |
| `features_azimuth.npz`, `features_azimuth.meta.json` | Azimuth's 2,780 × 627 feature matrix, with column names | `tests/reference/capture_features.py` |
| `features_rs3.npz`, `features_rs3.meta.json` | RS3's 2,780 × 632 feature matrix, with column names | `tests/reference/capture_features.py` |
| `features_sgdesigner.npz`, `features_sgdesigner.meta.json` | the Perl's 1,362 × 310 feature matrix, with column names | `tests/reference/capture_sgdesigner.py` |
| `batch_independence.tsv` | Azimuth and RS3 at 1 and 8 threads, 2,780 guides | `tests/reference/capture_batches.py` |
| `batch_independence_cpf1.tsv` | DeepCpf1 at 1 and 8 threads, 327 guides | `tests/reference/capture_batches.py` |

Each `.npz` is read with `allow_pickle=False` and comes back read-only. The
column names are as load-bearing as the numbers: `sglearn` builds its one-hot
columns over `['A', 'C', 'T', 'G']` and matches them by name through a
DataFrame, so a port assembling columns in `ACGT` order would score every guide
plausibly and wrongly.

### What a cell can be

| Cell | Means |
| --- | --- |
| a number | `repr` of a float; round-trips bit-exactly |
| `nan` | the row is outside the score's domain — **not** missing |
| `!ClassName` | the scorer raised for that row; the class is the measurement |

`nan` against `nan` is agreement, and `!X` against `!X` is agreement. A port that
turned a `nan` into `0.0`, or answered where the original declined, has changed
behaviour with no numeric divergence to show for it; `tests/parity.py` counts
those separately.

| Column | numbers | `nan` | refusals |
| --- | ---: | ---: | ---: |
| `azimuth`, `rs3`, `plmcrispr` | 2,780 | 0 | 463 |
| `cfdon` | 3,105 | 138 | 0 |
| `elevationon` | 2,656 | 124 | 0 |
| `deepcpf1`, `crispron*`, `sgdesigner*` | all rows | 0 | 0 |

The 463 refusals are `cas9_ngg_21`: a 21 nt spacer gives a 31 nt context and all
three scorers raise `ValueError`. The `nan`s are ALT guides at a position with no
reference guide, which CFD-on and Elevation-on cannot score.

## Where the guides come from

One locus, one variant panel, six searches:

* **BCL11A +58 erythroid enhancer**, chr2:60,495,215–60,496,479 (hg38), 1,264 bp
  — `benchmark/regions/bcl11a.bed`.
* **1000 Genomes GRCh38 2019 release**, 2,548 samples, SHAPEIT2-phased, 338 PASS
  records over this window — `benchmark/variants/1000G/1000G.chr2.bcl11a.vcf.gz`
  (Zheng-Bradley *et al.* 2017; Lowy-Gallego *et al.* 2019).

| Configuration | Guides | Reaches |
| --- | ---: | --- |
| `cas9_ngg_20` `-p NGG -g 20` | 454 | every Cas9 score at once, and the Elevation gate |
| `xcas9_ngn_20` `-p NGN -g 20` | 1,424 | the xCas9 branch; a degenerate PAM with four classes |
| `cas9_nrg_20` `-p NRG -g 20` | 902 | per-row PAM resolution, including non-`GG` PAMs |
| `cas9_ngg_21` `-p NGG -g 21` | 463 | off-geometry: a 31 nt context, so the refusal path |
| `cpf1_tttv_23` `-p TTTV -g 23 --right` | 115 | DeepCpf1; off the Elevation gate |
| `cpf1_tttn_23` `-p TTTN -g 23 --right` | 212 | `TTTT`, which `TTTV` cannot resolve to |

`guides.py` drives the production search path — `construct_regions` →
`reconstruct_haplotypes` → `encode_pam` → `encode_haplotypes` → `guides_search` →
`annotate_guides` — and stops where `scoring_guides` would be called. Annotation
is part of that path, not an extra: it reverse-complements every reverse-strand
guide, so a set captured before it holds half the guides on the wrong strand.

## Which environment produced what

| Environment | Interpreter | Scores | Also needs |
| --- | --- | --- | --- |
| `crisprhawk-dev` | Python 3.8.20 | Azimuth, RS3, PLM-CRISPR, CFD-on, Elevation-on, DeepCpf1 | — |
| `crispron-crisprhawk` | Python 3.10.21 | CRISPRon | TensorFlow 2.14.0, NumPy 1.26.4, RNAfold 2.6.4 |
| `sgdesigner-crisprhawk` | Python 3.7.12 | sgDesigner | scikit-learn 0.20.0, xgboost 0.80, joblib 0.13.2, NumPy 1.15.2, SciPy 1.1.0, Perl v5.32.1, a bundled x86-64 `RNAfold` |

Every file carries its own provenance block: the environment, interpreter
version, resolved version of every package on that score's inference path, host
platform, the sha256 of `guides.tsv` and `models.sha256` it was captured against,
and the commit. For the two external scores the orchestrating interpreter is
`crisprhawk-dev` and the environment that actually ran them is recorded under
`extra`, because conflating the two would misattribute the NumPy version.

## Reproducing and comparing

Rebuild an artefact (needs the models, and for `guides.py` a chromosome FASTA):

```bash
conda run -n crisprhawk-dev python tests/reference/fingerprint_models.py --check
conda run -n crisprhawk-dev python tests/reference/guides.py --check
conda run -n crisprhawk-dev python -m tests.reference.capture_scores
conda run -n crisprhawk-dev python -m tests.reference.capture_features
conda run -n crisprhawk-dev python -m tests.reference.capture_crispron
conda run -n crisprhawk-dev python -m tests.reference.capture_sgdesigner
conda run -n crisprhawk-dev python -m tests.reference.capture_batches
```

Compare a candidate against a committed artefact:

```bash
conda run -n crisprhawk-dev python -m tests.parity \
    tests/data/reference/scores_cas9.tsv /path/to/candidate.tsv
```

Check the current scorers still reproduce the vectors:

```bash
conda run -n crisprhawk-dev python -m tests.reference.rescore all
conda run -n crisprhawk-dev python -m pytest tests/ --rescore all
```

The suite's file-reading checks run with no models and no flags:

```bash
conda run -n crisprhawk-dev python -m pytest tests/
```

## Why this is one-way

Every environment above is already unbuildable, for a different reason:

* **Python 3.8 is off Bioconda** (dropped 2025-10-01; 3.9 followed on
  2026-01-01), so `crisprhawk-dev` cannot be resolved from current channels.
* **71 of its 99 packages came from PyPI** as cp38 wheels. `conda list --explicit`
  sees 28 of them, so there is no lockfile that would rebuild it.
* **`scikit-learn 0.20.0` will not install on any current interpreter**, and
  sgDesigner's twelve `.joblib` models do not unpickle anywhere else — in
  `crisprhawk-dev` they raise `No module named 'sklearn.svm.classes'`.
  `sgdesigner-crisprhawk` is the only place in the world those models still load.
* **sgDesigner's `RNAfold` is a prebuilt x86-64 ELF**, so these numbers can only
  ever be reproduced on this architecture.

So: **if a port disagrees with these numbers, the port is wrong until proven
otherwise.** There is no second opinion left to appeal to. Changing a committed
value is a decision to be argued for in a pull request, not a step in making a
test pass.

## Known gaps

Recorded here rather than discovered later.

### Coverage this locus cannot give

Issue #13's criterion 1 asks for guides containing `N` and for extreme GC.
Measured on this guide set:

| Branch | Status |
| --- | --- |
| guides containing `N` | **absent** — chr2:60,495,115–60,496,579 holds no `N` at all |
| GC ≥ 0.80 | **absent** — the highest spacer on this locus is 0.750 |
| GC ≤ 0.20 | 116 guides, minimum 0.150 |
| homopolymer run ≥ 4 | 1,563 guides |
| REF / ALT rows | 1,420 / 2,150 |
| position groups with / without a reference guide | 1,420 / 57 |

The two absences need a second region, not a better builder.
`tests/test_reference_vectors.py` asserts them **absent**, so adding a region
fails the test and the claim gets updated deliberately.

Per-score row counts are also below the 2,000 the issue asks for — 2,780 for the
Cas9 efficiency scores, 1,362 for CRISPRon and sgDesigner, 327 for DeepCpf1. BCL11A
+58 is 1,264 bp and contains only so many `TTTV` sites.

### Values that are not bit-stable

| Score | What moves | Measured |
| --- | --- | --- |
| DeepCpf1 | the batch it is scored in | 133 of 327 rows move, up to `7.62939453125e-06` — one `float32` ULP at a score near 64 |
| CRISPRon | nothing, now | its ensemble moved by up to `2e-06` with batch position until the capture switched to one sequence per batch |
| PLM-CRISPR, Elevation-on | batch position | about 1 ULP, seen between duplicate guides in one batch; not yet pinned |
| Azimuth, RS3 | nothing | bit-identical across one batch, eight chunks, and per-configuration batching |

DeepCpf1's port inherits that bound instead of bit-for-bit agreement, which is
why criterion 7 is met for Azimuth and RS3 and **not** for DeepCpf1.

### Values rounded before capture

* **CRISPRon.** `DeepCRISPRon_eval.py:132` writes `'%.2f' % sv`, so the score
  production reads has two decimals — 295 distinct predictions collapse to 284
  distinct cells. `crispron_raw` holds the prediction before that rounding; the
  capture asserts `'%.2f'` of it reproduces the pipeline's own text on every row.
* **sgDesigner.** Four roundings, not three: `int(p*100+0.5)`, then
  `(x-30.5)/(76-30.5)*100`, then `int(x+0.5)` in `Stacking_classification.py`,
  then `int($x+0.5)` again in `sgDesigner.pl:190`. The second is a no-op for
  non-negative values, but both languages truncate toward zero, so `-66` would
  arrive as `-65`. Negative scores are reachable — a first-stage `0` maps to
  `-67.03` — though no guide on this locus falls below a first-stage 31.
  `sgdesigner_probability` holds the value before all four.
* **Every `Guide` score setter** ends `str(round_score(value))`, which is
  `round(value, 4)` (`utils.py:213`). The captures therefore read
  `crisprhawk.scores.*` directly and never a `Guide` attribute.

### Model files fingerprinted but not read

Five of the 50, so a port knows what it does *not* have to replace:

| Score | File | Why |
| --- | --- | --- |
| Azimuth | `saved_models/V3_model_full.pickle` | the gene-position variant; unreachable without `aa_cut`/`percent_peptide` |
| RS3 | `rs3/target_model.pkl` | target-site model, unused by `predict_seq` |
| RS3 | `rs3/target_lite_model.pkl` | lite target-site model, unused by `predict_seq` |
| Elevation-on | `models/aggregation_model.pkl` | guide-level aggregation; `Predict(init_models=True)` never loads it |
| Elevation-on | `models/hmg_data.pkl` | Hsu/HMG evaluation data, used only by upstream tests |

### Things that look wrong and are reproduced on purpose

* **Elevation-on is fed 23-mers through a column named `30mer`.**
  `load_data.py:37` names its columns `30mer`/`30mer_mut` and fills them from
  `Target Sequence`/`Off-Target Sequence`; CRISPR-HAWK passes `guide.guidepam`,
  which is 20 + 3. The name is wrong, the behaviour is what produced these
  numbers.
* **Azimuth and RS3 are scored for xCas9**, though both were fit on SpCas9:
  `scoring.py:845` sends `SPCAS9` and `XCAS9` down the same path. 1,424 of the
  committed rows are xCas9.
* **`svm_scale` never scales sgDesigner's 310th feature.** It iterates
  `range(0, shape[1] - 1)`, so the last column keeps the zero its output array
  was created with — and that column is not inert, its raw range is 0.0–1.0. The
  SVM layer sees the scaled matrix; XGBoost is handed the unscaled one.
* **Four CRISPRon run artefacts are tracked in git** —
  `scores/crispron/output/{23mers.fa,30mers.fa,CRISPRparams.tsv,crispron.csv}`.
  They are *not* rewritten by a run: after many CRISPRon runs their mtimes are
  still the checkout date and `git status` is clean, and `CRISPRparams.tsv` is
  0 bytes. They were committed once by accident. The file a run *does* rewrite is
  `scores/crispron/temp_grna_id_ss.ps`, which is gitignored, as is
  `scores/sgdesigner/rna.ps`.

### Crashes these captures work around

Both are pre-existing and deferred to a later release; the captures retry rather
than hide them, and the attempt counts are committed in
`batch_independence*.tsv`.

* **Heap corruption.** `crisprhawk search` and the captures die on SIGSEGV at
  roughly one run in five, sometimes printing glibc's `corrupted size vs.
  prev_size`. It surfaces wherever the corrupted structure is next read — in an
  RS3 worker that is LightGBM's model-string parser, which makes it look
  RS3-specific; it is not. Not memory pressure: 181 GB was free.
* **Fork deadlock.** Loading the scoring models into a process and then letting
  it fork a `ProcessPoolExecutor` hangs the child at zero CPU indefinitely.
  Measured both ways round: with `tests/test_reference_vectors.py` ahead of
  `tests/test_scoring.py`, which is pytest's own alphabetical order, the suite
  hangs; reversed, the same tests pass in 4.3 s. This is why
  `tests/reference/rescore.py` runs in a subprocess. It is a production concern
  too — `_scoring_guides_cas9` runs the pooled scorers in sequence in one
  process.
