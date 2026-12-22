# Model-conversion environments

**Nothing in this directory is needed to run or install CRISPR-HAWK.** It is not
imported by `src/`, not collected by the test suite, and not shipped in the
wheel or the sdist. If you are here to use CRISPR-HAWK, you are in the wrong
directory.

## What this is for

Five of the eight on-target scores ship as frozen model artifacts that only
their original runtime can open: a scikit-learn 0.20 pickle names classes under
module paths that have not existed since 0.22, and a Keras SavedModel written
before TensorFlow 2.5 needs a TensorFlow that still understands it. Milestone
v0.3.0 converts each of them, once, into a plain NumPy archive that the shipped
code reads with `allow_pickle=False`.

That one-time conversion has to happen somewhere. These lockfiles pin the
*somewhere*, so that the conversion can be re-run and audited by whoever reviews
the port, rather than taken on trust. Issue #13 froze what the scores *output*;
this directory freezes the *means of conversion*.

## The three environments

| Environment | Python | Converts | Artifacts | Disk |
| --- | --- | --- | ---: | ---: |
| `crisprhawk-convert-sk11` | 3.8.20 | Azimuth, RS3, DeepCpf1, PLM-CRISPR, Elevation-on | 12 | 5.8 GB |
| `crisprhawk-convert-sk020` | 3.7.12 | sgDesigner | 12 | 0.54 GB |
| `crisprhawk-convert-tf214` | 3.10.21 | CRISPRon | 7 | 7.0 GB |

Two scores need no environment at all:

* **CFD-on** — its tables are plain dicts. #13 measured `pam_scores.pkl`
  byte-identical to CRISPRme2's, so there is nothing to recover.
* **CRISPRon's `energy_dics.pkl`** — a 3-tuple of plain dicts holding the
  dinucleotide, trinucleotide and tetranucleotide energy tables (16, 64 and 256
  keys). It unpickles under Python 3.8.20 and 3.12.13 with no TensorFlow
  present, so it needs only the same `allow_pickle=False` treatment as
  everything else. `tf214` still probes it, because an artifact nobody checks is
  an artifact nobody knows about.

## Creating an environment

All commands are run from the repository root.

### `sk11` — three steps, not one

This is the only environment that needs more than its lockfile. Two reasons.

**It has a PyPI half.** `conda list --explicit` emits URLs with hashes and is
the only format that reproduces a conda environment exactly, but it is blind to
pip. Of this environment's 99 packages it sees 28; the other 71 come from PyPI.
So there are two files, and the second is a `pip list --format=freeze` export of
70 of those 71. `pip freeze` is not used: it renders conda-built wheels as
version-less `name @ file:///home/conda/feedstock_root/...` lines that are not
installable anywhere else.

**It must be able to import `crisprhawk` itself.** PLM-CRISPR's `100.pt` was
written with `torch.save(net)`, so unpickling it needs the classes that defined
`net`. `plm_crispr.py` registers `train_general` and `Protein` under their bare
names in `sys.modules`, importing them from `crisprhawk.scores.plm_crispr`, and
`Protein.py` uses relative imports, so it has to load as part of the package.
The 71st PyPI package is `crisprhawk` itself; it is deliberately absent from the
lockfile, because `pip list --format=freeze` renders an editable install as a
bare `crisprhawk==0.2.2` that looks installable from an index and is not.

```sh
conda create -n crisprhawk-convert-sk11 \
    --file dev/convert/environments/crisprhawk-convert-sk11.conda.txt
conda run -n crisprhawk-convert-sk11 \
    pip install -r dev/convert/environments/crisprhawk-convert-sk11.pip.txt
conda run -n crisprhawk-convert-sk11 pip install -e .
```

The pip step does not disturb conda's work: all 28 conda-built packages keep
their exact build strings afterwards, and `pip install -e .` installs
`crisprhawk` and nothing else, leaving the pip set equal to the lockfile.
Measured on 2026-12-22.

### `sk020`

```sh
conda create -n crisprhawk-convert-sk020 \
    --file dev/convert/environments/crisprhawk-convert-sk020.conda.txt
```

One file: all 42 packages come from conda. Nothing is installed on top — the
sgDesigner artifacts are plain scikit-learn and xgboost objects carrying no
CRISPR-HAWK classes, and CRISPR-HAWK requires Python 3.8 or newer anyway.

It also carries `perl 5.32.1`, because the sgDesigner feature stack is still
upstream's `sgDesigner.pl`. The Perl interpreter is part of what this lockfile
preserves, not an accident.

### `tf214`

```sh
conda create -n crisprhawk-convert-tf214 \
    --file dev/convert/environments/crisprhawk-convert-tf214.conda.txt
```

One file: all 271 packages come from conda. It is the largest of the three
because conda-forge's `tensorflow 2.14.0` is a CUDA 11.8 build; the conversion
itself is CPU-only, and the size is the cost of pinning the exact build that
read these models.

It also carries `viennarna 2.6.4`, which supplies the `RNAfold` binary
CRISPRon's feature stack shells out to. That pin is part of the score: RNAfold's
output feeds the model's input vector, so a different ViennaRNA would change the
result.

## Checking that an environment works

A lockfile that solves but cannot load the model is not done. `check_loads.py`
loads every artifact an environment is responsible for and prints the class each
one deserializes to. It converts nothing and writes nothing.

```sh
conda run -n crisprhawk-convert-sk020 \
    python dev/convert/check_loads.py --environment sk020 --list
conda run -n crisprhawk-convert-sk020 \
    python dev/convert/check_loads.py --environment sk020
conda run -n crisprhawk-convert-sk020 \
    python dev/convert/check_loads.py --environment sk020 --group sgdesigner
```

The same file runs in all three environments: it imports nothing third-party at
module level, nothing from `crisprhawk` outside the one loader that needs it, and
its syntax is Python 3.7 compatible because `sk020` is Python 3.7.12. It pins
`CUDA_VISIBLE_DEVICES` to the empty string before any framework import, matching
upstream's `CRISPRon.sh` and the reference capture in
`tests/reference/crispron_predict.py` — #13's vectors are CPU-produced, so the
conversions that must agree with them have to be too.

Results on 2026-12-22, each in an environment created from its lockfile:

| Environment | Loaded | What the classes resolve to |
| --- | --- | --- |
| `sk11` | 12/12 | `sklearn.ensemble._gb.GradientBoostingRegressor`, `lightgbm.sklearn.LGBMRegressor`, an `h5py.File` of 12 keys, and `crisprhawk.scores.plm_crispr.train_general.sgrna_net` with 20,659,075 parameters |
| `sk020` | 12/12 | `sklearn.svm.classes.SVC` x5, `xgboost.sklearn.XGBClassifier` x5, `sklearn.linear_model.logistic.LogisticRegression`, and a `(310, 2)` ndarray |
| `tf214` | 7/7 | six `keras.src.engine.functional.Functional` graphs, inputs `[(None, 30, 4), (None, 1)]`, 238,691 parameters each |

`sklearn.svm.classes` is the module path that has not existed since scikit-learn
0.22. It is the whole reason `sk020` exists.

## Writing an archive

`archive.py` writes a `.npz` and its provenance JSON in one call, so that every
port records the same fields. The field set is CRISPRme2's, copied from
`src/crisprme2/scores/crispr_bulge_score/models/crispr_bulge_provenance.json`
rather than invented here, plus an `agreement` block.

`agreement` is the one block a converter cannot fill: the comparison against the
reference vectors in `tests/data/reference/` happens in the *target* environment,
once the port exists, which is a different Python from the one that read the
model. So there are two entry points — `write_archive()` runs in the conversion
environment, `record_agreement()` fills the block in place afterwards, having
first re-hashed the archive so that a parity figure cannot be attached to a file
that has since been rebuilt. Six of its nine required keys — `rows`, `agree`,
`exact`, `max_abs`, `max_rel`, `mismatches` — are `tests/parity.py`'s own field
names, so a port hands a `ColumnReport`'s values over without translating them;
the other three, `reference`, `tolerance` and `measured_by`, say which artifact
was compared, what counted as agreement, and by which command.

`write_archive()` reads its own output back before returning: every array must
reload under `allow_pickle=False`, with the dtype, shape and values it was
written with, and the recorded `bytes` and `sha256` must describe the file on
disk.

One thing not to misread: that `sha256` identifies **the file, not the arrays**.
Writing the same four arrays gives 758 bytes under NumPy 1.15.2 and 838 under
1.24.4, while the raw array payloads hash identically — the difference is zip
container and compression metadata. Use `sources` and `agreement` to say
anything about the data.

```sh
conda run -n crisprhawk-convert-sk020 python dev/convert/test_archive.py
conda run -n crisprhawk-convert-sk11 python -m pytest dev/convert/test_archive.py
```

Only `sk11` has pytest; `sk020` and `tf214` are pinned environments with no test
runner, and adding one would change the environments this directory exists to
preserve. So the tests are plain functions with bare asserts and the module
carries its own runner — the first form above works everywhere. 22/22 under
Python 3.7.12 with NumPy 1.15.2, 3.8.20 with 1.24.4, 3.10.21 with 1.26.4, and
3.12.13 with 2.2.6.

That range is also the helper's compatibility target. It must run wherever a
model loads, which includes `sk020`: Python 3.7, NumPy 1.15.2. No walrus, no
positional-only parameters, no `functools.cached_property`.

## The assumption all of this rests on

These lockfiles name conda-forge URLs for builds that are years old. They work
because conda-forge does not garbage-collect old builds. If that ever changes,
`sk020` in particular cannot be rebuilt — Python 3.7 has been off Bioconda for
years, and nothing else can open those twelve joblib files.

Checked on **2026-12-22**, by `HEAD` request against the URLs in the `sk020`
lockfile:

```
200  python-3.7.12-hf930737_100_cpython.tar.bz2
200  libxgboost-0.80-hf484d3e_1001.tar.bz2
200  _py-xgboost-mutex-2.0-cpu_0.tar.bz2
```

and by a dry-run solve of the same lockfile, which resolved cleanly:

```sh
conda create -n crisprhawk-convert-sk020-probe --dry-run \
    --file dev/convert/environments/crisprhawk-convert-sk020.conda.txt
```

Re-check that date if a conversion ever needs redoing, and treat a
failure as a reason to recover the environment from a machine that still has it,
not as a reason to substitute newer builds.

## What is kept on disk

Keeping ~13 GB of environments that are used once each is not worth it, so after
verification `crisprhawk-convert-sk11` and `crisprhawk-convert-tf214` were
deleted; their lockfiles are the record. After deleting them, a dry-run solve of
each lockfile still resolved, which is the moment that claim is worth making:

```sh
conda create -n crisprhawk-convert-sk11 --dry-run \
    --file dev/convert/environments/crisprhawk-convert-sk11.conda.txt
conda create -n crisprhawk-convert-tf214 --dry-run \
    --file dev/convert/environments/crisprhawk-convert-tf214.conda.txt
```

`crisprhawk-convert-sk020` is kept, because Python 3.7 is the one that could
realistically become unrecreatable.

Separately, **keep the existing `sgdesigner-crisprhawk` prefix until v0.5.0
ships.** It is the environment `crisprhawk-convert-sk020.conda.txt` was exported
from, and until sgDesigner is ported it is the only proof that the export was
faithful.

## Known gaps

* `elevation/models/aggregation_model.pkl` and `hmg_data.pkl` cannot be opened
  in any of these environments, and no score reads them. Tracing
  `builtins.open` through an Elevation-on call shows it opens exactly five
  pickles and never those two; they belong to Elevation's off-target
  aggregation pipeline, which CRISPR-HAWK does not run. `aggregation_model.pkl`
  references `sklearn.ensemble.gradient_boosting`, removed in scikit-learn 0.22;
  `hmg_data.pkl` predates the pandas 1.0 `BlockManager` protocol.
  `check_loads.py --list` reports both as `unreadable`.
* These environments are developer tools and have no CI coverage. They are
  verified by hand, on the dates recorded above.

## Files

```
dev/convert/
├── README.md                                   this file
├── archive.py                                  the shared archive + provenance writer
├── test_archive.py                             its tests, on synthetic arrays only
├── check_loads.py                              the load probe
└── environments/
    ├── crisprhawk-convert-sk11.conda.txt       28 packages
    ├── crisprhawk-convert-sk11.pip.txt         70 packages
    ├── crisprhawk-convert-sk020.conda.txt      42 packages
    └── crisprhawk-convert-tf214.conda.txt      271 packages
```
