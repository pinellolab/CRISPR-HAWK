"""Re-run sgDesigner's stacking classifier, keeping the probability it rounds away.

Issue #13, action 13.8. Helper for :mod:`tests.reference.capture_sgdesigner`, run
by ``conda run -n sgdesigner-crisprhawk``; it cannot be imported from
``crisprhawk-dev``, where the twelve ``.joblib`` models do not unpickle at all
(``No module named 'sklearn.svm.classes'``).

Why this exists
---------------
The score CRISPR-HAWK reads has passed through four roundings. In
``Stacking_classification.py`` the second-layer logistic regression's
probability, a ``float64`` in ``[0, 1]``, becomes::

    int(p * 100 + 0.5)                      # -> integer 0..100
    (x - 30.5) / (76 - 30.5) * 100          # re-normalised, can leave [0, 100]
    int(x + 0.5)                            # -> integer

and ``sgDesigner.pl`` then applies ``int($x + 0.5)`` to that integer a second
time. Nothing writes the probability out, so without re-running the stack the
only reference available is an integer with about 45 reachable values - a target
a port can hit while being wrong by a whole percentage point of probability.

``Stacking_classification.py`` cannot be imported: it reads
``SGDESIGNER_TEMP_DIR`` and runs the whole prediction at module level. So
``stacking_predict`` and ``svm_scale`` are copied here verbatim, quirks included,
and the capture checks that putting this module's probability back through the
four roundings reproduces the committed integer on every row. A drifted copy
would not survive that.

Two quirks are load-bearing and are kept exactly as they are:

* ``svm_scale`` iterates ``range(0, shape[1] - 1)``, so the **last** of the 310
  features is never scaled - it stays the zero the output array was created
  with, whatever its input value.
* The SVM layer sees those scaled features; the XGBoost layer is handed the
  **unscaled** matrix.

Usage
-----
::

    conda run -n sgdesigner-crisprhawk python tests/reference/sgdesigner_stack.py \\
        --features TEMPDIR/custom_features_v2.0.txt \\
        --models ROOT/models

Writes ``label<TAB>probability<TAB>svm_mean<TAB>xgboost_mean`` to stdout, one
line per feature row, floats as ``repr``.
"""

import argparse
import os
import sys
from typing import List, Optional, Tuple

import numpy as np
from numpy import array, empty, zeros

#: Models in the stack: five SVMs, five XGBoost classifiers, one logistic
#: regression over their two means, plus the training feature ranges.
FOLDS = 5


def read_features(path: str) -> np.ndarray:
    """Read the Perl's feature file.

    ``readTest`` from ``Stacking_classification.py``, which takes every
    tab-separated field of every line as a float.

    Parameters
    ----------
    path : str
        Path to ``custom_features_v2.0.txt``.

    Returns
    -------
    numpy.ndarray
        Rows by features, ``float64``.
    """
    with open(path) as handle:
        lines = handle.readlines()
    data_feature = []
    for line in lines:
        elements = line.strip().split("\t")
        data_feature.append([float(elements[i]) for i in range(0, len(elements))])
    features: np.ndarray = array(data_feature)
    return features


def svm_scale(
    feature: np.ndarray, ranges: np.ndarray, lower: float, upper: float
) -> np.ndarray:
    """Min-max scale the features the SVM layer sees.

    Verbatim from ``Stacking_classification.py``, including the ``shape[1] - 1``
    bound that leaves the last column at zero.

    Parameters
    ----------
    feature : numpy.ndarray
        Unscaled features.
    ranges : numpy.ndarray
        Per-column ``(min, max)`` from ``train_range.joblib``.
    lower : float
        Bottom of the target interval.
    upper : float
        Top of the target interval.

    Returns
    -------
    numpy.ndarray
        Scaled features.
    """
    feature_scaled: np.ndarray = zeros((feature.shape[0], feature.shape[1]))
    for i in range(0, feature.shape[1] - 1):
        feat = feature[:, i]
        min_val = ranges[i, 0]
        max_val = ranges[i, 1]
        if (max_val - min_val) != 0:
            feat_std = (feat - min_val) / (max_val - min_val)
            feature_scaled[:, i] = feat_std * (upper - lower) + lower
        else:
            feature_scaled[:, i] = zeros((feature.shape[0],))
    return feature_scaled


def stacking_predict(
    features_test: np.ndarray, models: str
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Run the two-layer stack and return its layers, not just its output.

    Verbatim from ``Stacking_classification.py``, except that the two
    second-layer inputs are returned alongside the label and the probability:
    they are what tells a failing port which layer moved.

    Parameters
    ----------
    features_test : numpy.ndarray
        The Perl's 310 features, one row per window.
    models : str
        Directory holding the ``.joblib`` files.

    Returns
    -------
    tuple of numpy.ndarray
        Labels, probabilities, SVM-layer means, XGBoost-layer means.
    """
    import joblib  # noqa: PLC0415 - sklearn 0.20 is slow to import

    ntest = features_test.shape[0]
    second_test = zeros((ntest, 2))
    svm_test_kf = empty((FOLDS, ntest))
    boost_test_kf = empty((FOLDS, ntest))

    train_range = joblib.load(os.path.join(models, "train_range.joblib"))
    features_test_scale = svm_scale(features_test, train_range, 0, 1)

    for i in range(0, FOLDS):
        svm_classifier = joblib.load(os.path.join(models, f"SVM_model{i}.joblib"))
        svm_test_kf[i, :] = svm_classifier.predict_proba(features_test_scale)[:, 1]
    svm_test = svm_test_kf.mean(axis=0)
    second_test[:, 0] = svm_test

    for j in range(0, FOLDS):
        boost_classifier = joblib.load(
            os.path.join(models, f"XGBoost_model{j}.joblib")
        )
        boost_test_kf[j, :] = boost_classifier.predict_proba(features_test)[:, 1]
    boost_test = boost_test_kf.mean(axis=0)
    second_test[:, 1] = boost_test

    second_layer_classifier = joblib.load(
        os.path.join(models, "second_logistic_model.joblib")
    )
    label_pred = second_layer_classifier.predict(second_test)
    prob_pred = second_layer_classifier.predict_proba(second_test)[:, 1]
    return label_pred, prob_pred, svm_test, boost_test


def main(argv: Optional[List[str]] = None) -> int:
    """Print one line of stack output per feature row.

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
    parser.add_argument(
        "--features", required=True, help="TEMPDIR/custom_features_v2.0.txt"
    )
    parser.add_argument("--models", required=True, help="directory of .joblib models")
    args = parser.parse_args(argv)

    features = read_features(args.features)
    labels, probabilities, svm_mean, boost_mean = stacking_predict(
        features, args.models
    )
    for row in range(features.shape[0]):
        sys.stdout.write(
            f"{float(labels[row])!r}\t{float(probabilities[row])!r}\t"
            f"{float(svm_mean[row])!r}\t{float(boost_mean[row])!r}\n"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
