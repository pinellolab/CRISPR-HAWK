"""Tests for the scoring dispatcher and the public per-score wrappers.

The three tests that actually run a model take both their input and their
expected value from the committed reference vectors (issue #13, action 13.11).
They used to assert ``0.472``, ``-0.996`` and ``47.265`` against a synthetic
guide - numbers with no recorded provenance, so a disagreement could not be told
from a model that had changed underneath them. Those numbers were still correct
when they were replaced; nothing about them was wrong except that nothing could
say why they were right.

They also called ``prepare_scoring_models()``, which **downloads** any missing
model from ``_MODEL_CATALOGUE``. On a fresh checkout that meant asserting a
pinned number against whatever those URLs served that day. The
``models_available`` fixture replaces it: it verifies the files on disk against
``tests/data/reference/models.sha256`` and skips when they do not match, so these
tests never download and never compare against bytes the vectors were not
captured from.
"""

import os

import pytest

from crisprhawk.guide import Guide
from crisprhawk.scoring import (
    azimuth_score,
    cfdon_score,
    deepcpf1_score,
    elevationon_score,
    group_guides_position,
    rs3_score,
)
from tests.reference import vectors
from tests.reference.guides import guide_from_row, read_guides

#: Committed artefacts these tests read their inputs and expectations from.
GUIDES = "tests/data/reference/guides.tsv"
CAS9_SCORES = "tests/data/reference/scores_cas9.tsv"
CPF1_SCORES = "tests/data/reference/scores_cpf1.tsv"

#: Decimals ``Guide``'s score setters keep: every one of them ends
#: ``str(round_score(value))``, which is ``round(value, 4)`` (``utils.py:203``).
#: So a wrapper can only ever be checked to this many places, which is why the
#: captures read ``crisprhawk.scores.*`` directly instead.
SETTER_DECIMALS = 4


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


def reference_guide(config):
    """Take the first guide of *config* from the committed set, with its key.

    Chosen by position rather than by a hard-coded identifier so that the test
    says what it means - "a real guide from this configuration" - and so that
    rebuilding the guide set does not need the test edited.

    Parameters
    ----------
    config : str
        Configuration name.

    Returns
    -------
    tuple
        The row key and the rebuilt :class:`Guide`.
    """
    for row in read_guides(repo_path(GUIDES)):
        if row["config"] == config:
            return row["ref_id"], guide_from_row(row)
    raise AssertionError(f"no guide for configuration {config!r}")


def committed_cell(path, key, score):
    """Read one cell out of a committed vector file.

    Parameters
    ----------
    path : str
        Repository-relative path to the vector file.
    key : str
        The row's ``ref_id``.
    score : str
        Column name.

    Returns
    -------
    float
        The captured value.
    """
    _, rows, _ = vectors.read_scores(repo_path(path))
    for row in rows:
        if row[vectors.KEY_COLUMN] == key:
            cell = row[score]
            assert not isinstance(cell, str), f"{key}/{score} is a refusal, not a value"
            return cell
    raise AssertionError(f"{path} has no row {key!r}")


def make_guide_ngg(**kwargs):
    """Build a synthetic NGG guide for the plumbing tests.

    Still synthetic on purpose: the tests below that use it monkeypatch the
    scorer, so what they check is that the dispatcher groups, calls and assigns
    correctly. A real guide would make them slower and no stronger.

    Parameters
    ----------
    **kwargs
        Overrides for the defaults.

    Returns
    -------
    Guide
        The guide.
    """
    defaults = dict(
        position_start=1,
        position_stop=24,
        sequence="C" * 10 + "AGCTTAGCTAGCTAGCTAGCTAG" + "C" * 10,
        guidelen=23,
        pamlen=3,
        direction=1,
        samples="sample1",
        variants="var1",
        posmap={i: i for i in range(10 + 20 + 3 + 10)},
        afs={},
        debug=False,
        right=True,
        hapid="hap1",
    )
    defaults.update(kwargs)
    return Guide(**defaults)


@pytest.mark.models
def test_azimuth_score(models_available):
    """The wrapper reproduces the captured Azimuth value for a real guide."""
    key, guide = reference_guide("cas9_ngg_20")
    expected = committed_cell(CAS9_SCORES, key, "azimuth")
    scored = azimuth_score([guide], 1, verbosity=0, debug=False)
    assert float(scored[0].azimuth_score) == pytest.approx(
        round(expected, SETTER_DECIMALS), abs=0
    )


@pytest.mark.models
def test_rs3_score(models_available):
    """The wrapper reproduces the captured RS3 value for a real guide."""
    key, guide = reference_guide("cas9_ngg_20")
    expected = committed_cell(CAS9_SCORES, key, "rs3")
    scored = rs3_score([guide], 1, verbosity=0, debug=False)
    assert float(scored[0].rs3_score) == pytest.approx(
        round(expected, SETTER_DECIMALS), abs=0
    )


@pytest.mark.models
def test_deepcpf1_score(models_available):
    """The wrapper reproduces the captured DeepCpf1 value for a real guide.

    Compared at the setter's four decimals rather than to the bit. DeepCpf1 was
    measured in action 13.10 moving by up to ``7.6e-06`` when its batch changes,
    and this scores a batch of one against a cell captured in a batch of 115; four
    decimals is coarser than that divergence, so the comparison is sound, but it
    could not be tightened without the batch matching too.
    """
    key, guide = reference_guide("cpf1_tttv_23")
    expected = committed_cell(CPF1_SCORES, key, "deepcpf1")
    scored = deepcpf1_score([guide], 1, verbosity=0, debug=False)
    assert float(scored[0].deepcpf1_score) == pytest.approx(
        round(expected, SETTER_DECIMALS), abs=0
    )


def test_group_guides_position():
    """Guides at one position are grouped into a reference and its members."""
    guides = [make_guide_ngg(samples="REF"), make_guide_ngg(samples="ALT")]
    grouped = group_guides_position(guides, debug=False)
    assert isinstance(grouped, dict)
    for value in grouped.values():
        assert isinstance(value, tuple)


def test_cfdon_score(monkeypatch):
    """The dispatcher assigns CFD-on's values back onto the right guides."""
    guides = [make_guide_ngg(samples="REF"), make_guide_ngg(samples="ALT")]
    monkeypatch.setattr("crisprhawk.scoring.cfdon", lambda ref, gs, debug: [0.9, 0.8])
    scored = cfdon_score(guides, verbosity=0, debug=False)
    assert all(guide.cfdon_score in ("0.9", "0.8") for guide in scored)


def test_elevationon_score(monkeypatch):
    """The dispatcher returns what Elevation-on handed back."""
    guides = [make_guide_ngg(samples="REF"), make_guide_ngg(samples="ALT")]
    monkeypatch.setattr("crisprhawk.scoring.elevationon", lambda groups: guides)
    scored = elevationon_score(guides, verbosity=0, debug=False)
    assert scored == guides
