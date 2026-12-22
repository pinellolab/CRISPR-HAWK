"""Shared fixtures and options for the test suite.

Issue #13, action 13.11. The reference-vector tests need the scoring models on
disk, and CI has none, so they must skip rather than fail there.
"""

import contextlib
import io
import os

import pytest

#: Repository root, from this file's location.
REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

#: Flag that opts into re-running the scorers against the committed vectors.
RESCORE_FLAG = "--rescore"


def pytest_addoption(parser):
    """Register the suite's own options.

    Parameters
    ----------
    parser : pytest.Parser
        The option parser pytest hands plugins.
    """
    parser.addoption(
        RESCORE_FLAG,
        action="store",
        default="",
        metavar="CONFIG",
        help=(
            "re-run the scorers and compare against the committed reference "
            "vectors: a configuration name from tests/data/reference/guides.tsv, "
            "a comma-separated list of them, or 'all'. Off by default because it "
            "loads every model and takes tens of seconds."
        ),
    )


def pytest_configure(config):
    """Declare the suite's markers.

    Parameters
    ----------
    config : pytest.Config
        The session configuration.
    """
    config.addinivalue_line(
        "markers", "models: needs the scoring models on disk; skipped without them"
    )


@pytest.fixture(scope="session")
def repo_root():
    """The repository root.

    Returns
    -------
    str
        Absolute path.
    """
    return REPO_ROOT


@pytest.fixture(scope="session")
def models_available():
    """Skip the test unless the models on disk are the ones that were captured.

    Not merely "are the files there": the reference vectors were computed against
    specific bytes, and comparing against a different build of the same model
    would produce a divergence that looks like a code regression. The manifest is
    the only thing that can tell those apart, so a mismatch skips too, with the
    reason named.

    Returns
    -------
    bool
        True when the manifest matches.
    """
    from tests.reference import fingerprint_models

    manifest = os.path.join(REPO_ROOT, "tests/data/reference/models.sha256")
    if not os.path.isfile(manifest):
        pytest.skip(f"no model manifest at {manifest}")
    cwd = os.getcwd()
    captured = io.StringIO()
    try:
        os.chdir(REPO_ROOT)
        # The checker prints a line per artefact; a fixture should be quiet
        # unless it has something to say, and what it has to say is the skip.
        with contextlib.redirect_stdout(captured):
            status = fingerprint_models.main(["--check"])
    finally:
        os.chdir(cwd)
    if status != 0:
        pytest.skip(
            "the scoring models on disk do not match models.sha256; the "
            "reference vectors were captured against the manifest's bytes"
        )
    return True


@pytest.fixture(scope="session")
def rescore_configs(request):
    """Which configurations to re-score, from the command line.

    Returns
    -------
    list of str
        Configuration names, empty when the flag was not given.
    """
    from tests.reference.guides import CONFIGS

    value = request.config.getoption(RESCORE_FLAG)
    if not value:
        return []
    known = [config.name for config in CONFIGS]
    if value == "all":
        return known
    names = [name.strip() for name in value.split(",") if name.strip()]
    unknown = [name for name in names if name not in known]
    if unknown:
        raise pytest.UsageError(
            f"{RESCORE_FLAG}: unknown configuration(s) {', '.join(unknown)}; "
            f"known: {', '.join(known)}, or 'all'"
        )
    return names
