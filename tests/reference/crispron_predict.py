"""Re-predict CRISPRon's ensemble at full precision, inside its own environment.

Issue #13, action 13.7. Helper for :mod:`tests.reference.capture_crispron`, run
by ``conda run -n crispron-crisprhawk``; it is **not** importable from
``crisprhawk-dev``, which has no TensorFlow.

Why this exists
---------------
``DeepCRISPRon_eval.py:132`` writes its result with ``'%.2f' % sv``, so the only
CRISPRon value production ever sees is rounded to two decimals. Two decimals is a
weak parity target: a port of the ensemble could be wrong by 0.005 and still
agree with every committed cell. This helper re-runs the same six SavedModels
over the same inputs and prints the averaged prediction before that rounding, so
the port has a target with every bit in it.

Nothing here is a reimplementation of the model. The preprocessing is copied from
``DeepCRISPRon_eval.py`` line for line - the one-hot alphabet ``ACGT`` with ``U``
folded onto ``T``, the ``float32`` arrays, the scalar taken from column 6 of
``CRISPRparams.tsv`` - and the averaging reproduces its accumulation order,
because summing six ``float32`` values is not associative and a different order
changes the last bits. The capture then checks that ``'%.2f'`` of every value
printed here reproduces ``crispron.csv`` exactly; if the copy had drifted, that
check would fail.

One row at a time
-----------------
The one place this departs from ``DeepCRISPRon_eval.py`` is batching: it calls
``model.predict`` once over the whole array, and this calls it once per sequence.

That is not a style preference. Keras splits a ``predict`` call into mini-batches
of 32, so a sequence's value depends on where it sits in the array - the last 16
of 496 rows are multiplied in a differently shaped GEMM from the first 480.
Measured on this guide set: the three Cas9 configurations submit the *same* 496
windows in different orders, and 63 of them came back differing between
configurations, by up to 2e-6 absolute, about 1e-7 relative. Disabling oneDNN did
not change that. Predicting one row at a time removes it completely: all 496
shared windows then agree bit for bit.

A reference vector that moves when its neighbours are reordered is not a
reference vector, and batch independence is a property action 13.10 has to
assert, so this is the behaviour to capture. The cost is about 54 s per
configuration instead of 9 s, which is nothing for a capture run by hand once.
Production is unaffected either way, since it only ever reads two decimals.

Usage
-----
::

    conda run -n crispron-crisprhawk python tests/reference/crispron_predict.py \\
        --thirty-mers OUTDIR/30mers.fa \\
        --params OUTDIR/CRISPRparams.tsv \\
        --models MODELDIR [MODELDIR ...]

Writes ``id<TAB>repr(prediction)`` to stdout, one line per sequence, in the order
``30mers.fa`` lists them. The model directories must be given in the order the
shell pipeline globs them - ``sorted()`` over ``data/deep_models/best/*/`` -
since that is the order the ensemble average accumulates in.
"""

import argparse
import os
import sys
from collections import OrderedDict
from typing import Any, Dict, List, Optional, Sequence, Tuple

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "2")

# Not the fix for the batch dependence below - that was measured and ruled out,
# the same 30-mer still moved with oneDNN off - but kept off anyway: it is one
# fewer way for a committed reference to depend on which CPU captured it.
os.environ.setdefault("TF_ENABLE_ONEDNN_OPTS", "0")

import numpy as np

#: Input width and one-hot depth, from ``DeepCRISPRon_eval.py``.
ELENGTH = 30
EDEPTH = 4

#: Column of ``CRISPRparams.tsv`` the network takes as its scalar input. Index 6
#: counts ``guideID`` and ``guideSeq``, so it is ``CRISPRoff_score``.
DELTA_GB_COLUMN = 6

#: Base to one-hot index. ``U`` folds onto ``T``; anything else is an error,
#: which is why guides containing ``N`` never reach the model.
BASE_INDEX: Dict[str, int] = {
    "A": 0,
    "a": 0,
    "C": 1,
    "c": 1,
    "G": 2,
    "g": 2,
    "T": 3,
    "t": 3,
    "U": 3,
    "u": 3,
}


def read_thirty_mers(path: str) -> "OrderedDict[str, str]":
    """Read the pipeline's ``30mers.fa``.

    A two-line-per-record reader rather than Biopython's, so the helper depends
    on nothing but NumPy and TensorFlow.

    Parameters
    ----------
    path : str
        Path to ``30mers.fa``.

    Returns
    -------
    OrderedDict
        Sequence id to sequence, in file order.

    Raises
    ------
    ValueError
        If an id repeats or a sequence is not :data:`ELENGTH` nt.
    """
    sequences: "OrderedDict[str, str]" = OrderedDict()
    name: Optional[str] = None
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                if name in sequences:
                    raise ValueError(f"{path}: sequence id {name!r} repeats")
                sequences[name] = ""
            else:
                if name is None:
                    raise ValueError(f"{path}: sequence data before any id")
                sequences[name] += line
    for name, sequence in sequences.items():
        if len(sequence) != ELENGTH:
            raise ValueError(
                f"{path}: {name} is {len(sequence)} nt, expected {ELENGTH}"
            )
    return sequences


def read_delta_gb(path: str) -> Dict[str, float]:
    """Read the scalar input out of ``CRISPRparams.tsv``.

    Parameters
    ----------
    path : str
        Path to ``CRISPRparams.tsv``.

    Returns
    -------
    dict
        Sequence id to ``CRISPRoff_score``.

    Raises
    ------
    ValueError
        If the column is not a float.
    """
    values: Dict[str, float] = {}
    with open(path) as handle:
        handle.readline()  # header
        for number, line in enumerate(handle, start=2):
            fields = line.rstrip("\n").split("\t")
            try:
                values[fields[0]] = float(fields[DELTA_GB_COLUMN])
            except (IndexError, ValueError) as error:
                raise ValueError(f"{path}:{number}: no float in column 6") from error
    return values


def encode(
    sequences: "OrderedDict[str, str]", delta_gb: Dict[str, float]
) -> Tuple[np.ndarray, np.ndarray]:
    """Build the two model inputs.

    Parameters
    ----------
    sequences : OrderedDict
        Sequence id to 30-mer, in model-input order.
    delta_gb : dict
        Sequence id to its scalar.

    Returns
    -------
    tuple of numpy.ndarray
        The one-hot array, shape ``(n, 30, 4)``, and the scalar array, shape
        ``(n,)``; both ``float32``, as the model was trained with.

    Raises
    ------
    KeyError
        If a sequence has no scalar.
    ValueError
        If a sequence holds a base the alphabet does not cover.
    """
    onehot: np.ndarray = np.zeros(
        (len(sequences), ELENGTH, EDEPTH), dtype=np.float32
    )
    scalar: np.ndarray = np.zeros((len(sequences)), dtype=np.float32)
    for row, (name, sequence) in enumerate(sequences.items()):
        for column, base in enumerate(sequence):
            try:
                onehot[row][column][BASE_INDEX[base]] = 1
            except KeyError:
                raise ValueError(
                    f"{name} holds {base!r}, which the model has no input for"
                ) from None
        scalar[row] = delta_gb[name]
    return onehot, scalar


def predict(
    model_dirs: Sequence[str], onehot: np.ndarray, scalar: np.ndarray
) -> List[float]:
    """Average the ensemble's predictions.

    Reproduces ``DeepCRISPRon_eval.py``'s accumulation exactly: each model's
    output is divided by the model count and added in turn, starting from an
    integer zero. ``float32`` addition is not associative, so neither the
    division nor the order is incidental.

    Each sequence is predicted as its own batch of one, so its value is a
    function of that sequence and nothing else; see this module's docstring.

    Parameters
    ----------
    model_dirs : Sequence[str]
        SavedModel directories, in the order the pipeline globs them.
    onehot : numpy.ndarray
        One-hot input.
    scalar : numpy.ndarray
        Scalar input.

    Returns
    -------
    list of float
        One averaged prediction per input row.
    """
    from tensorflow.keras import models  # noqa: PLC0415 - import cost is the point

    rows = onehot.shape[0]
    per_model: List[List[float]] = []
    for directory in model_dirs:
        model = models.load_model(directory)
        model.compile(loss="mse", metrics=["mae", "mse"])
        per_model.append(
            [
                model.predict(
                    [onehot[row : row + 1], scalar[row : row + 1]], verbose=0
                )[0][0]
                for row in range(rows)
            ]
        )
    count = len(model_dirs)
    # An integer zero, not 0.0, and the annotation is List[Any] because of it:
    # the terms are numpy float32, and `0 + float32` stays float32 where
    # `0.0 + float32` widens to float64 and changes every digit after the sixth.
    averaged: List[Any] = [0 for _ in range(rows)]
    for model_index in range(count):
        averaged = [
            averaged[row] + per_model[model_index][row] / count
            for row in range(rows)
        ]
    return [float(value) for value in averaged]


def main(argv: Optional[List[str]] = None) -> int:
    """Print one full-precision prediction per input sequence.

    Parameters
    ----------
    argv : list of str, optional
        Command-line arguments.

    Returns
    -------
    int
        Process exit status.
    """
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--thirty-mers", required=True, help="OUTDIR/30mers.fa")
    parser.add_argument("--params", required=True, help="OUTDIR/CRISPRparams.tsv")
    parser.add_argument(
        "--models", required=True, nargs="+", help="SavedModel directories, in order"
    )
    args = parser.parse_args(argv)

    sequences = read_thirty_mers(args.thirty_mers)
    delta_gb = read_delta_gb(args.params)
    onehot, scalar = encode(sequences, delta_gb)
    values = predict(args.models, onehot, scalar)
    for name, value in zip(sequences, values):
        sys.stdout.write(f"{name}\t{value!r}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
