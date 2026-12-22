#!/usr/bin/env python
"""Load probe for the CRISPR-HAWK model-conversion environments.

Each conversion environment pinned under ``environments/`` exists for one
reason: to open model artifacts that no current runtime can open. This script
checks that an environment actually does so, by loading every artifact assigned
to it and printing the class each one deserializes to.

It converts nothing and writes nothing. It is the verification step of issue
#14, run once per environment after that environment has been created from its
lockfile. A lockfile that solves but cannot load the model is not done.

The same file runs in all three environments, so it imports nothing
third-party at module level, and nothing from ``crisprhawk`` outside the one
loader that needs it. Its syntax is Python 3.7 compatible, because ``sk020``
is Python 3.7.12.

Examples
--------
List what an environment is expected to open, without loading anything::

    python dev/convert/check_loads.py --environment sk11 --list

Load all of it::

    python dev/convert/check_loads.py --environment sk11

Load one group::

    python dev/convert/check_loads.py --environment sk11 --group plm_crispr
"""

import argparse
import importlib
import os
import sys
import traceback

from typing import Any, Callable, Dict, List, Sequence, Tuple

# Keep every loader on the CPU. A load probe has no use for a GPU, and
# TensorFlow 2.14 otherwise claims the whole of every visible device just to
# read six SavedModels. It also keeps this file consistent with the rest of the
# pipeline: upstream's CRISPRon.sh and the reference capture in
# tests/reference/crispron_predict.py both pin CUDA_VISIBLE_DEVICES to the empty
# string, so the vectors frozen in #13 are CPU-produced and the conversions that
# have to agree with them must be too. Set before any framework import.
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

#: Repository root, inferred from this file's location (``dev/convert/``).
DEFAULT_REPO = os.path.abspath(
    os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, os.pardir)
)

#: Scores package, relative to the repository root.
SCORES_ROOT = os.path.join("src", "crisprhawk", "scores")

#: Longest artifact description printed before it is truncated.
DESCRIPTION_WIDTH = 96

#: Members of a container listed by :func:`describe` before it gives up.
CONTAINER_MEMBERS = 4


def _repo(relpath: str) -> Tuple[str, str]:
    """Build a locator for a path inside the repository.

    Parameters
    ----------
    relpath : str
        Path relative to the repository root.

    Returns
    -------
    tuple of (str, str)
        A ``("repo", relpath)`` locator.
    """
    return ("repo", relpath)


def _scores(relpath: str) -> Tuple[str, str]:
    """Build a locator for a path inside the scores package.

    Parameters
    ----------
    relpath : str
        Path relative to ``src/crisprhawk/scores``.

    Returns
    -------
    tuple of (str, str)
        A ``("repo", relpath)`` locator.
    """
    return _repo(os.path.join(SCORES_ROOT, relpath))


def _installed(spec: str) -> Tuple[str, str]:
    """Build a locator for a path inside an installed package.

    Parameters
    ----------
    spec : str
        ``<module>/<path>``, resolved against the module's directory at load
        time.

    Returns
    -------
    tuple of (str, str)
        An ``("installed", spec)`` locator.
    """
    return ("installed", spec)


#: CRISPRon's six-model ensemble, each a TensorFlow SavedModel directory.
_CRISPRON_MODELS = [
    (
        "crispron",
        _scores("crispron/data/deep_models/best/{}.model.best".format(index)),
        "savedmodel",
    )
    for index in range(1, 7)
]

#: sgDesigner's twelve joblib artifacts, in the order the stack applies them.
_SGDESIGNER_MODELS = (
    [
        (
            "sgdesigner",
            _scores("sgdesigner/models/SVM_model{}.joblib".format(i)),
            "joblib",
        )
        for i in range(5)
    ]
    + [
        (
            "sgdesigner",
            _scores("sgdesigner/models/XGBoost_model{}.joblib".format(i)),
            "joblib",
        )
        for i in range(5)
    ]
    + [
        (
            "sgdesigner",
            _scores("sgdesigner/models/second_logistic_model.joblib"),
            "joblib",
        ),
        ("sgdesigner", _scores("sgdesigner/models/train_range.joblib"), "joblib"),
    ]
)

#: Artifacts each environment is responsible for opening, as
#: ``(group, locator, loader)``. The groups match the score names used in
#: ``tests/reference/fingerprint_models.py``.
INVENTORY = {
    "sk11": [
        ("azimuth", _scores("azimuth/saved_models/V3_model_nopos.pickle"), "pickle"),
        ("azimuth", _scores("azimuth/saved_models/V3_model_full.pickle"), "pickle"),
        ("rs3", _installed("rs3/RuleSet3.pkl"), "joblib"),
        ("deepcpf1", _scores("deepCpf1/weights/Seq_deepCpf1_weights.h5"), "h5"),
        ("plm_crispr", _scores("plm_crispr/models/100.pt"), "plm_checkpoint"),
        ("plm_crispr", _scores("plm_crispr/models/SpCas9.esm.pt"), "torch"),
        ("plm_crispr", _scores("plm_crispr/models/xCas9.esm.pt"), "torch"),
        ("elevationon", _scores("elevation/models/base_model.pkl"), "pickle"),
        ("elevationon", _scores("elevation/models/gspred.pkl"), "pickle"),
        ("elevationon", _scores("elevation/models/cd33.pkl"), "pickle"),
        ("elevationon", _scores("elevation/models/calibration_models.pkl"), "pickle"),
        ("elevationon", _scores("elevation/models/guideseq_data.pkl"), "pickle"),
    ],
    "sk020": _SGDESIGNER_MODELS,
    "tf214": _CRISPRON_MODELS
    + [("crispron", _scores("crispron/data/model/energy_dics.pkl"), "pickle")],
}

#: Artifacts present in the repository that no environment can open, and that
#: no score reads. Both belong to Elevation's off-target aggregation pipeline,
#: which CRISPR-HAWK does not run: tracing ``builtins.open`` through an
#: Elevation-on call shows it reads exactly the five pickles listed above.
#:
#:   * ``aggregation_model.pkl`` references ``sklearn.ensemble.gradient_boosting``,
#:     a module path removed in scikit-learn 0.22, so it needs an older
#:     scikit-learn than the one that produced the reference vectors.
#:   * ``hmg_data.pkl`` is a pandas pickle written before the 1.0 ``BlockManager``
#:     protocol and fails under pandas 1.4.4 with
#:     ``object.__new__(BlockManager) is not safe``.
#:
#: They are listed here rather than omitted silently, so that the next reader
#: does not have to rediscover why the inventory stops at five.
UNREADABLE = [
    _scores("elevation/models/aggregation_model.pkl"),
    _scores("elevation/models/hmg_data.pkl"),
]

#: Modules whose versions are reported before an environment is probed.
WITNESSES = {
    "sk11": ["numpy", "sklearn", "lightgbm", "h5py", "torch"],
    "sk020": ["numpy", "scipy", "sklearn", "xgboost", "joblib"],
    "tf214": ["numpy", "tensorflow"],
}


def qualname(obj: Any) -> str:
    """Return the fully qualified class path of an object.

    The module path is the point of this script: ``sklearn.svm.classes.SVC``
    and ``sklearn.svm._classes.SVC`` are the same class under two import paths,
    and only the first can unpickle sgDesigner's models.

    Parameters
    ----------
    obj : object
        Any object.

    Returns
    -------
    str
        ``<module>.<class>``.
    """
    cls = type(obj)
    return "{}.{}".format(getattr(cls, "__module__", "?"), cls.__name__)


def describe(obj: Any, depth: int = 1) -> str:
    """Summarise a deserialized object as a line of text.

    Containers are opened one level, because several of these artifacts are
    tuples or dicts whose interesting part is a member.

    Parameters
    ----------
    obj : object
        The object to summarise.
    depth : int
        Container levels still to open.

    Returns
    -------
    str
        A one-line description.
    """
    if depth > 0 and isinstance(obj, (tuple, list)):
        shown = [describe(member, depth - 1) for member in obj[:CONTAINER_MEMBERS]]
        if len(obj) > CONTAINER_MEMBERS:
            shown.append("...+{}".format(len(obj) - CONTAINER_MEMBERS))
        return "{}[{}]".format(qualname(obj), ", ".join(shown))
    if depth > 0 and isinstance(obj, dict):
        keys = sorted(str(key) for key in obj)
        shown = keys[:CONTAINER_MEMBERS]
        if len(keys) > CONTAINER_MEMBERS:
            shown.append("...+{}".format(len(keys) - CONTAINER_MEMBERS))
        return "{}({} keys: {})".format(qualname(obj), len(keys), ", ".join(shown))
    shape = getattr(obj, "shape", None)
    if shape is not None:
        return "{} shape={}".format(qualname(obj), tuple(shape))
    return qualname(obj)


def load_pickle(path: str) -> str:
    """Load a pickle and describe what it contains.

    Parameters
    ----------
    path : str
        Path to the pickle.

    Returns
    -------
    str
        Description of the loaded object.
    """
    import pickle

    with open(path, "rb") as handle:
        return describe(pickle.load(handle))


def load_joblib(path: str) -> str:
    """Load a joblib dump and describe what it contains.

    Parameters
    ----------
    path : str
        Path to the dump.

    Returns
    -------
    str
        Description of the loaded object.
    """
    import joblib

    return describe(joblib.load(path))


def load_h5(path: str) -> str:
    """Open an HDF5 weights file and describe its top-level keys.

    Parameters
    ----------
    path : str
        Path to the ``.h5`` file.

    Returns
    -------
    str
        Description of the opened file.
    """
    import h5py

    with h5py.File(path, "r") as handle:
        keys = sorted(handle.keys())
        return "h5py.File({} top-level keys: {})".format(
            len(keys), ", ".join(keys[:CONTAINER_MEMBERS])
        )


def load_torch(path: str) -> str:
    """Load a plain torch checkpoint and describe what it contains.

    Parameters
    ----------
    path : str
        Path to the ``.pt`` file.

    Returns
    -------
    str
        Description of the loaded object.
    """
    import torch

    return describe(torch.load(path, map_location="cpu", weights_only=False))


def load_plm_checkpoint(path: str) -> str:
    """Load PLM-CRISPR's full-object checkpoint through the shipped loader.

    ``100.pt`` was written with ``torch.save(net)``, so unpickling it needs the
    classes that defined ``net``. Those live in ``crisprhawk.scores.plm_crispr``
    and are registered under their bare names by the shipped loader, which is
    therefore what this probe calls: the question is whether the environment can
    do what the port will do, not whether it can load bytes.

    Parameters
    ----------
    path : str
        Path to ``100.pt``. Only checked for existence; the shipped loader
        resolves the path itself.

    Returns
    -------
    str
        Description of the loaded module.

    Raises
    ------
    IOError
        If ``path`` does not exist.
    """
    if not os.path.isfile(path):
        raise IOError("missing checkpoint: {}".format(path))
    import torch

    from crisprhawk.scores.plm_crispr.plm_crispr import _load_model

    net = _load_model(torch.device("cpu"))
    parameters = sum(int(tensor.numel()) for tensor in net.parameters())
    return "{} ({} parameters)".format(qualname(net), parameters)


def load_savedmodel(path: str) -> str:
    """Load a TensorFlow SavedModel directory and describe the graph.

    Parameters
    ----------
    path : str
        Path to the SavedModel directory.

    Returns
    -------
    str
        Description of the loaded model.
    """
    from tensorflow.keras import models

    model = models.load_model(path)
    return "{} (inputs={}, params={})".format(
        qualname(model),
        [tuple(tensor.shape) for tensor in model.inputs],
        model.count_params(),
    )


#: Loader for each artifact kind, by the name used in :data:`INVENTORY`.
LOADERS: Dict[str, Callable[[str], str]] = {
    "pickle": load_pickle,
    "joblib": load_joblib,
    "h5": load_h5,
    "torch": load_torch,
    "plm_checkpoint": load_plm_checkpoint,
    "savedmodel": load_savedmodel,
}


def resolve(locator: Tuple[str, str], repo: str) -> str:
    """Turn a locator into an absolute filesystem path.

    Parameters
    ----------
    locator : tuple of (str, str)
        A ``("repo", relpath)`` or ``("installed", "<module>/<path>")``
        locator.
    repo : str
        Repository root.

    Returns
    -------
    str
        Absolute path.

    Raises
    ------
    ValueError
        If the locator kind is unknown, or if an installed module is a
        namespace package and so has no directory.
    """
    kind, spec = locator
    if kind == "repo":
        return os.path.join(repo, spec)
    if kind == "installed":
        module_name, _, relpath = spec.partition("/")
        module = importlib.import_module(module_name)
        origin = getattr(module, "__file__", None)
        if origin is None:
            raise ValueError(
                "{} is a namespace package and has no directory to resolve "
                "{!r} against".format(module_name, relpath)
            )
        return os.path.join(os.path.dirname(os.path.abspath(origin)), relpath)
    raise ValueError("unknown locator kind: {}".format(kind))


def report_witnesses(environment: str) -> None:
    """Print the versions that identify an environment.

    Parameters
    ----------
    environment : str
        Environment name.
    """
    print("python     {}".format(sys.version.split()[0]))
    for name in WITNESSES[environment]:
        try:
            module = importlib.import_module(name)
        except Exception as error:  # pragma: no cover - reported, not raised
            print("{:10s} MISSING ({})".format(name, type(error).__name__))
            continue
        print("{:10s} {}".format(name, getattr(module, "__version__", "?")))


def probe(
    artifacts: Sequence[Tuple[str, Tuple[str, str], str]], repo: str
) -> List[Tuple[str, str, str]]:
    """Load every artifact and collect one outcome per artifact.

    Parameters
    ----------
    artifacts : sequence
        ``(group, locator, loader)`` triples.
    repo : str
        Repository root.

    Returns
    -------
    list of tuple of (str, str, str)
        ``(status, label, detail)`` per artifact, where status is ``"ok"`` or
        ``"FAIL"``.
    """
    outcomes: List[Tuple[str, str, str]] = []
    for group, locator, loader in artifacts:
        label = "{}/{}".format(group, os.path.basename(locator[1]))
        try:
            path = resolve(locator, repo)
            detail = LOADERS[loader](path)
            status = "ok"
        except Exception as error:  # pragma: no cover - reported, not raised
            detail = "{}: {}".format(type(error).__name__, error)
            status = "FAIL"
            traceback.print_exc(file=sys.stderr)
        if len(detail) > DESCRIPTION_WIDTH:
            detail = detail[: DESCRIPTION_WIDTH - 3] + "..."
        print("{:5s} {:48s} {}".format(status, label, detail))
        sys.stdout.flush()
        outcomes.append((status, label, detail))
    return outcomes


def parse_args(argv: Sequence[str]) -> argparse.Namespace:
    """Parse the command line.

    Parameters
    ----------
    argv : sequence of str
        Arguments, excluding the program name.

    Returns
    -------
    argparse.Namespace
        Parsed arguments.
    """
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--environment",
        required=True,
        choices=sorted(INVENTORY),
        help="which conversion environment is being probed",
    )
    parser.add_argument(
        "--group",
        action="append",
        default=None,
        help="probe only this score group; repeatable",
    )
    parser.add_argument(
        "--repo",
        default=DEFAULT_REPO,
        help="repository root (default: inferred from this file's location)",
    )
    parser.add_argument(
        "--list",
        action="store_true",
        help="print the artifacts and exit without loading anything",
    )
    return parser.parse_args(list(argv))


def main(argv: Sequence[str]) -> int:
    """Run the probe.

    Parameters
    ----------
    argv : sequence of str
        Arguments, excluding the program name.

    Returns
    -------
    int
        0 if every artifact loaded, 1 otherwise.
    """
    args = parse_args(argv)
    artifacts = INVENTORY[args.environment]
    if args.group:
        wanted = set(args.group)
        artifacts = [item for item in artifacts if item[0] in wanted]
        if not artifacts:
            print("no artifacts in groups: {}".format(", ".join(sorted(wanted))))
            return 1
    if args.list:
        for group, locator, loader in artifacts:
            print("{:12s} {:16s} {}".format(group, loader, locator[1]))
        for locator in UNREADABLE:
            print("{:12s} {:16s} {}".format("-", "unreadable", locator[1]))
        return 0
    report_witnesses(args.environment)
    print("")
    outcomes = probe(artifacts, args.repo)
    failed = [label for status, label, _ in outcomes if status != "ok"]
    print("")
    print(
        "{}/{} artifacts loaded in {}".format(
            len(outcomes) - len(failed), len(outcomes), args.environment
        )
    )
    if failed:
        print("failed: {}".format(", ".join(failed)))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
