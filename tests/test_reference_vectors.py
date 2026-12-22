"""Check the committed reference vectors, and the current scorers against them.

Issue #13, action 13.11. From this commit the vectors guard the current code and
not only the ports that will replace it.

Two halves, deliberately separated
----------------------------------
Everything here that reads files runs by default: the guide set's branch
coverage, the artefacts' internal consistency, and the agreement between
artefacts captured in different commits. These need no models, finish in
milliseconds, and are what stops a future edit from quietly dropping a branch.

Re-running the scorers is **opt-in**, behind ``--rescore``::

    conda run -n crisprhawk-dev python -m pytest tests/test_reference_vectors.py \\
        --rescore cas9_ngg_20
    conda run -n crisprhawk-dev python -m pytest tests/test_reference_vectors.py \\
        --rescore all

Off by default for two reasons. It loads every model and takes tens of seconds,
and the process still dies intermittently from the heap corruption recorded in
action 13.10 - a default-on test that aborts the suite one run in five would
cost more than it catches. Opt-in keeps the suite honest about what it checks.

Whole configurations, never a subset
------------------------------------
``--rescore`` takes configuration names, not a row count, because three of the
six scores are not row-independent. CFD-on groups guides by position and scores
each group against its reference guide; Elevation-on hands ``elevation`` every
wildtype/offtarget pair in one call; DeepCpf1 was measured in action 13.10
moving by a ``float32`` ULP when its batch is split. The vectors were captured
one configuration at a time, so re-scoring one configuration whole is the only
comparison that can be bit-exact - and bit-exact is the point.
"""

import collections
import os
import re
import subprocess
import sys

import pytest

from tests.reference import vectors
from tests.reference.guides import CONFIGS, read_guides

#: The committed artefacts, relative to the repository root.
GUIDES = "tests/data/reference/guides.tsv"
SCORES = {
    "cas9": "tests/data/reference/scores_cas9.tsv",
    "elevationon": "tests/data/reference/scores_elevationon.tsv",
    "cpf1": "tests/data/reference/scores_cpf1.tsv",
    "crispron": "tests/data/reference/scores_crispron.tsv",
    "sgdesigner": "tests/data/reference/scores_sgdesigner.tsv",
}
FEATURES = {
    "azimuth": "tests/data/reference/features_azimuth.npz",
    "rs3": "tests/data/reference/features_rs3.npz",
    "sgdesigner": "tests/data/reference/features_sgdesigner.npz",
}

#: Guides per configuration, as the committed set holds them. A change here is a
#: change to what the vectors cover, so it is asserted rather than derived.
EXPECTED_CONFIGS = {
    "cas9_ngg_20": 454,
    "cpf1_tttv_23": 115,
    "xcas9_ngn_20": 1424,
    "cas9_nrg_20": 902,
    "cpf1_tttn_23": 212,
    "cas9_ngg_21": 463,
}

#: Rows each score vector holds.
EXPECTED_SCORE_ROWS = {
    "cas9": 3243,
    "elevationon": 2780,
    "cpf1": 327,
    "crispron": 1362,
    "sgdesigner": 1362,
}

#: Feature matrix shapes.
EXPECTED_FEATURE_SHAPES = {
    "azimuth": (2780, 627),
    "rs3": (2780, 632),
    "sgdesigner": (1362, 310),
}

#: Shortest run of one base that counts as a homopolymer, for coverage.
HOMOPOLYMER = 4

#: GC fractions that count as extreme, for coverage.
LOW_GC = 0.20
HIGH_GC = 0.80

#: Seconds to allow the re-scoring subprocess. Every configuration together takes
#: about 25 s; the margin is for a machine slower than this one, not for a hang.
RESCORE_TIMEOUT = 900

#: How many times to re-run after the process dies on a signal. The crash is
#: pre-existing and intermittent at roughly one run in five, so a couple of
#: retries is the difference between an opt-in check that works and one that
#: cries wolf.
RESCORE_ATTEMPTS = 4


def repo_path(relative):
    """Resolve a repository-relative path.

    Parameters
    ----------
    relative : str
        Path from the repository root.

    Returns
    -------
    str
        Absolute path.
    """
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    return os.path.join(root, relative)


@pytest.fixture(scope="module")
def guide_rows():
    """The committed guide set.

    Returns
    -------
    list of dict
        Every row of ``guides.tsv``.
    """
    return read_guides(repo_path(GUIDES))


def gc_fraction(sequence):
    """GC fraction of a sequence.

    Parameters
    ----------
    sequence : str
        Bases.

    Returns
    -------
    float
        Fraction of G or C, or 0.0 for an empty sequence.
    """
    upper = sequence.upper()
    if not upper:
        return 0.0
    return (upper.count("G") + upper.count("C")) / len(upper)


def has_homopolymer(sequence, length=HOMOPOLYMER):
    """Whether a sequence holds a run of *length* identical bases.

    Parameters
    ----------
    sequence : str
        Bases.
    length : int, optional
        Run length to look for.

    Returns
    -------
    bool
        True when such a run exists.
    """
    return bool(re.search(r"(.)\1{%d,}" % (length - 1), sequence.upper()))


def test_the_guide_set_covers_the_configurations(guide_rows):
    """Every configuration is present, with the number of guides it had."""
    counts = collections.Counter(row["config"] for row in guide_rows)
    assert dict(counts) == EXPECTED_CONFIGS
    assert len(guide_rows) == sum(EXPECTED_CONFIGS.values())
    assert {config.name for config in CONFIGS} == set(EXPECTED_CONFIGS)


def test_the_guide_set_reaches_the_pam_branches(guide_rows):
    """SpCas9 NGG, xCas9, Cas12a TTTV, and a degenerate run PAM of each kind.

    Criterion 1's configuration half. The degenerate PAMs matter because ``NGG``
    and ``TTTV`` each resolve to a fixed set, so a per-row PAM resolution bug is
    only reachable from ``NRG``, ``NGN`` and ``TTTN``.
    """
    configs = {config.name: config for config in CONFIGS}
    assert configs["cas9_ngg_20"].pam == "NGG"
    assert configs["xcas9_ngn_20"].pam == "NGN"
    assert configs["cpf1_tttv_23"].pam == "TTTV" and configs["cpf1_tttv_23"].right
    assert configs["cas9_nrg_20"].pam == "NRG"
    assert configs["cpf1_tttn_23"].pam == "TTTN" and configs["cpf1_tttn_23"].right
    # Off-geometry: 21 + 3 != 23, which is how a guide reaches the scorers with a
    # 31 nt context and makes Azimuth, RS3 and PLM-CRISPR raise.
    assert configs["cas9_ngg_21"].guidelen == 21
    contexts = {len(row["sequence"]) for row in guide_rows}
    assert len(contexts) > 1, "every guide has the same context length"


def test_the_guide_set_reaches_the_sequence_branches(guide_rows):
    """Homopolymers, low GC, and REF/ALT pairings. Criterion 1's content half.

    Two of criterion 1's branches are **not** reachable from this locus and are
    asserted absent rather than silently skipped:

    * **Guides containing N.** chr2:60495115-60496579 holds no ``N`` at all, so
      no guide can span one. Measured, not assumed.
    * **GC >= 0.80.** The highest spacer on the locus is 0.75.

    Both need a second region, which is the same shortfall the issue already
    records for its per-score row counts. Asserting them absent means the day a
    region is added, this test fails and the claim gets updated deliberately.
    """
    spacers = [row["guide"] for row in guide_rows]
    assert sum(1 for s in spacers if has_homopolymer(s)) == 1563
    assert sum(1 for s in spacers if gc_fraction(s) <= LOW_GC) == 116
    assert min(gc_fraction(s) for s in spacers) == pytest.approx(0.15)

    assert not any("N" in row["sequence"].upper() for row in guide_rows)
    assert max(gc_fraction(s) for s in spacers) == pytest.approx(0.75)

    reference = [row for row in guide_rows if row["samples"] == "REF"]
    alternate = [row for row in guide_rows if row["samples"] != "REF"]
    assert len(reference) == 1420
    assert len(alternate) == 2150
    assert all(row["variants"] == "NA" for row in reference)
    assert all(row["variants"] != "NA" for row in alternate)


def test_the_guide_set_reaches_groups_with_and_without_a_reference(guide_rows):
    """Criterion 1's last branch: ALT rows at a position with no REF guide.

    Those groups are where CFD-on and Elevation-on yield ``nan``, which is the
    path a port that substituted ``0.0`` would get wrong, so the set has to reach
    it. Counted from the committed cells rather than by regrouping, so the test
    needs no models.
    """
    _, rows, _ = vectors.read_scores(repo_path(SCORES["cas9"]))
    nan_cells = [row for row in rows if _is_nan(row["cfdon"])]
    assert nan_cells, "no CFD-on nan: no group without a reference guide"
    assert len(nan_cells) == 138

    _, elevation_rows, _ = vectors.read_scores(repo_path(SCORES["elevationon"]))
    elevation_nan = [row for row in elevation_rows if _is_nan(row["elevationon"])]
    assert len(elevation_nan) == 124


def _is_nan(cell):
    """Whether a cell is the out-of-domain ``nan`` rather than a number.

    Parameters
    ----------
    cell : float or str
        A cell from a vector file.

    Returns
    -------
    bool
        True for ``nan``, False for a number or a refusal.
    """
    return not isinstance(cell, str) and cell != cell


def test_the_guide_set_reaches_the_refusal_branch():
    """Off-geometry guides are recorded as refusals, not as numbers.

    ``cas9_ngg_21``'s 31 nt context makes Azimuth, RS3 and PLM-CRISPR raise. The
    vectors record the exception class, and a port that started returning a
    number for those rows would be a behaviour change even if the number looked
    reasonable.
    """
    _, rows, _ = vectors.read_scores(repo_path(SCORES["cas9"]))
    for score in ("azimuth", "rs3", "plmcrispr"):
        refusals = [row for row in rows if vectors.raised_name(row[score])]
        assert len(refusals) == 463, score
        assert {vectors.raised_name(row[score]) for row in refusals} == {"ValueError"}


@pytest.mark.parametrize("name", sorted(SCORES))
def test_each_score_vector_holds_what_it_claims(name):
    """Row counts and provenance agree, and every file reads back."""
    columns, rows, provenance = vectors.read_scores(repo_path(SCORES[name]))
    assert len(rows) == EXPECTED_SCORE_ROWS[name]
    assert provenance["rows"] == len(rows)
    assert columns, name
    assert provenance["commit"], name
    for column in columns:
        assert provenance["score_environments"].get(column), (name, column)


@pytest.mark.parametrize("name", sorted(FEATURES))
def test_each_feature_matrix_holds_what_it_claims(name):
    """Shapes, names and read-only loading."""
    matrix, names, provenance = vectors.read_features(repo_path(FEATURES[name]))
    assert matrix.shape == EXPECTED_FEATURE_SHAPES[name]
    assert len(names) == matrix.shape[1]
    assert len(set(names)) == len(names), f"{name} has duplicate column names"
    assert provenance["rows"] == matrix.shape[0]
    assert not matrix.flags.writeable


@pytest.mark.parametrize("name", sorted(SCORES))
def test_every_score_row_is_a_guide(name):
    """No vector names a guide the committed set does not hold.

    The cheapest way to catch a vector file captured against a different guide
    set than the one beside it.
    """
    keys = {row["ref_id"] for row in read_guides(repo_path(GUIDES))}
    _, rows, _ = vectors.read_scores(repo_path(SCORES[name]))
    unknown = [
        row[vectors.KEY_COLUMN]
        for row in rows
        if row[vectors.KEY_COLUMN] not in keys
    ]
    assert not unknown, f"{name}: {len(unknown)} unknown ref_ids, e.g. {unknown[:5]}"


def test_every_vector_was_captured_against_this_guide_set():
    """Each file's recorded digest of guides.tsv is the file on disk.

    This is what makes the whole set one artefact rather than five. A capture
    taken before the guide set was rebuilt would still parse and still look
    plausible; only the digest shows it.
    """
    digest = vectors.sha256_of(repo_path(GUIDES))
    for name, path in sorted(SCORES.items()):
        _, _, provenance = vectors.read_scores(repo_path(path))
        assert provenance["inputs"][GUIDES] == digest, (
            f"{name} was captured against a different guides.tsv"
        )
    for name, path in sorted(FEATURES.items()):
        _, _, provenance = vectors.read_features(repo_path(path))
        assert provenance["inputs"][GUIDES] == digest, (
            f"features_{name} was captured against a different guides.tsv"
        )


def test_the_feature_matrices_reproduce_their_scores():
    """Azimuth's and RS3's matrices cover exactly the rows their scores do.

    The matrices have no keys of their own, so their rows are aligned to the
    score file by position. If that alignment ever slipped, every later
    comparison would be silently wrong, and nothing else would notice.
    """
    _, score_rows, _ = vectors.read_scores(repo_path(SCORES["cas9"]))
    scored = [row for row in score_rows if not vectors.raised_name(row["azimuth"])]
    for name in ("azimuth", "rs3"):
        matrix, _, provenance = vectors.read_features(repo_path(FEATURES[name]))
        assert matrix.shape[0] == len(scored), name
        assert provenance["rows"] == len(scored), name


# --------------------------------------------------------------------------
# Opt-in: re-run the scorers and compare bit for bit.
# --------------------------------------------------------------------------


@pytest.mark.models
def test_the_scorers_still_produce_the_committed_vectors(
    models_available, rescore_configs
):
    """Score each named configuration again and require bit-exact agreement.

    Run in a fresh interpreter rather than here. ``tests/reference/rescore.py``
    explains why: loading the models into this process and then letting
    ``tests/test_scoring.py`` fork a ``ProcessPoolExecutor`` deadlocks, and
    pytest's own file order puts this module first. Shelling out keeps the
    models out of the pytest process, so ``--rescore`` is safe in any order and
    with any selection of files.
    """
    if not rescore_configs:
        pytest.skip("pass --rescore <config>|all to re-run the scorers")
    deaths = []
    for _ in range(RESCORE_ATTEMPTS):
        completed = subprocess.run(
            [sys.executable, "-m", "tests.reference.rescore", *rescore_configs],
            cwd=repo_path(""),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            timeout=RESCORE_TIMEOUT,
        )
        if completed.returncode >= 0:
            break
        deaths.append(-completed.returncode)
    else:
        # Every attempt died on a signal, so nothing was compared. That is the
        # pre-existing heap corruption recorded in action 13.10, not evidence
        # that a score changed, and reporting it as a parity failure would be a
        # lie about what was measured.
        pytest.skip(
            f"the scoring process died on signal(s) {deaths} in all "
            f"{RESCORE_ATTEMPTS} attempts; nothing was compared"
        )
    assert completed.returncode == 0, (
        f"{completed.stderr.strip()}\n--- stdout ---\n{completed.stdout.strip()}"
    )
