#!/usr/bin/env python
"""Compare two built distributions and report every difference.

Three issues in milestone v0.3.0 change packaging metadata and each of them
claims, as part of its acceptance criteria, that the built artifacts do not
change in some specific way. #15 single-sources the metadata and claims the
wheel is identical; #26 rewrites ``package_data`` wholesale and needs to show
exactly what that did; #25 moves the interpreter and must not move anything
else. A diff of two builds is the only cheap way to check any of that, so this
tool exists to make the comparison a habit rather than a one-off.

What it compares
----------------
1. The wheel's member list.
2. The sdist's member list, with the ``<name>-<version>/`` prefix stripped so
   that a version bump does not read as every file moving.
3. The **contents** of every member present in both. This is the part that
   matters and the part a file-list diff hides: deleting ``setup.cfg`` does not
   remove ``setup.cfg`` from the sdist, because setuptools generates a stub in
   its place, so the member list is identical and the file is unrecognisable.
4. ``METADATA`` and ``PKG-INFO`` field by field rather than line by line, since
   fields such as ``Classifier`` and ``Requires-Dist`` repeat and a line diff
   over a reordered block is unreadable.

Accepting a difference
----------------------
Every difference is reported under a stable key of three colon-separated parts,
``<archive>:<action>:<path>``, which ``--expect`` matches with shell globs:

    wheel:removed:crisprhawk/scores/foo.py
    sdist:changed:setup.cfg
    wheel:removed:crisprhawk-0.2.2.dist-info/METADATA#Home-page

A metadata field's path is ``<member>#<field>``. The member is part of it
because an sdist holds two metadata files — ``PKG-INFO`` and
``src/crisprhawk.egg-info/PKG-INFO`` — and a change usually appears in both; one
key for both would hide which.

Two members are derived rather than authored, and will differ whenever anything
else does: ``*.dist-info/RECORD`` holds a hash of every other member, and
``*.egg-info/SOURCES.txt`` lists the sdist's own contents. They are reported
like anything else, because a change in either *alone* would be worth knowing
about, but they are the usual things to pass to ``--expect``.

An expectation that does **not** occur is itself reported and is also a failure.
A difference that was supposed to happen and stopped happening is news, and the
point of writing expectations into the command rather than into prose is that
they are checked.

Examples
--------
Build two revisions and compare them::

    mkdir before after
    git archive HEAD~1 | tar -x -C before
    git archive HEAD   | tar -x -C after
    (cd before && python -m build -o ../d-before)
    (cd after  && python -m build -o ../d-after)
    python dev/packaging/compare_dists.py d-before d-after

Accept the differences #15's deletion is expected to produce::

    python dev/packaging/compare_dists.py d-before d-after \
        --expect 'sdist:removed:setup.py' \
        --expect 'sdist:changed:setup.cfg' \
        --expect '*:removed:*#Home-page' \
        --expect '*:removed:*#Author' \
        --expect '*:removed:*#Dynamic' \
        --expect '*:changed:*/RECORD' \
        --expect '*:changed:*/SOURCES.txt'
"""

import argparse
import difflib
import fnmatch
import posixpath
import sys
import tarfile
import zipfile

from pathlib import Path
from typing import Dict, List, NamedTuple, Optional, Sequence, Tuple

#: Members compared field by field rather than byte by byte, wherever they
#: appear in either archive.
METADATA_NAMES = ("METADATA", "PKG-INFO")

#: Lines of unified diff shown for a changed text member before truncating.
MAX_DIFF_LINES = 40

#: Pseudo-field :func:`parse_metadata` files the long description under, so that
#: a changed README is one difference rather than hundreds.
BODY_FIELD = "<body>"

#: A member is treated as text if its first block decodes as UTF-8 and holds no
#: NUL. Only affects how a difference is *displayed*, never whether one is
#: found.
TEXT_SNIFF_BYTES = 8192


class Difference(NamedTuple):
    """One reported difference.

    Attributes
    ----------
    key : str
        ``<scope>:<action>:<name>``, the string ``--expect`` matches against.
    detail : str
        Human-readable explanation, possibly several lines.
    """

    key: str
    detail: str


def find_one(directory: Path, suffix: str) -> Path:
    """Find the single file with a given suffix in a directory.

    Parameters
    ----------
    directory : pathlib.Path
        Directory to search.
    suffix : str
        Suffix to match, for example ``.whl``.

    Returns
    -------
    pathlib.Path
        The matching file.

    Raises
    ------
    SystemExit
        If *directory* does not exist, or if there is not exactly one match:
        guessing which of several wheels was meant is how a comparison ends up
        reassuring and wrong.
    """
    if not directory.is_dir():
        raise SystemExit("not a directory: {}".format(directory))
    matches = sorted(p for p in directory.iterdir() if p.name.endswith(suffix))
    if len(matches) != 1:
        names = ", ".join(p.name for p in matches) or "none"
        raise SystemExit(
            "expected exactly one {} in {}, found {}: {}".format(
                suffix, directory, len(matches), names
            )
        )
    return matches[0]


def read_wheel(path: Path) -> Dict[str, bytes]:
    """Read a wheel's members.

    Parameters
    ----------
    path : pathlib.Path
        The ``.whl`` file.

    Returns
    -------
    dict of str to bytes
        Member path to contents, directory entries omitted.
    """
    members = {}
    with zipfile.ZipFile(path) as archive:
        for info in archive.infolist():
            if info.is_dir():
                continue
            members[info.filename] = archive.read(info)
    return members


def read_sdist(path: Path) -> Dict[str, bytes]:
    """Read an sdist's members, stripping the top-level directory.

    Parameters
    ----------
    path : pathlib.Path
        The ``.tar.gz`` file.

    Returns
    -------
    dict of str to bytes
        Member path to contents, relative to the archive's root directory, with
        directory entries omitted.
    """
    members = {}
    with tarfile.open(path, "r:gz") as archive:
        for info in archive.getmembers():
            if not info.isfile():
                continue
            _, _, relative = info.name.partition("/")
            if not relative:
                continue
            handle = archive.extractfile(info)
            if handle is None:  # pragma: no cover - isfile() already excludes it
                continue
            members[relative] = handle.read()
    return members


def is_text(data: bytes) -> bool:
    """Guess whether a member is worth showing as a diff.

    Parameters
    ----------
    data : bytes
        The member's contents.

    Returns
    -------
    bool
        True if the leading bytes decode as UTF-8 and contain no NUL.
    """
    head = data[:TEXT_SNIFF_BYTES]
    if b"\x00" in head:
        return False
    try:
        head.decode("utf-8")
    except UnicodeDecodeError:
        return False
    return True


def parse_metadata(data: bytes) -> List[Tuple[str, str]]:
    """Parse an RFC 822 metadata file into ordered field/value pairs.

    The body after the first blank line is the long description; it is returned
    under the pseudo-field :data:`BODY_FIELD` so that a changed README is reported
    as one difference rather than hundreds.

    Parameters
    ----------
    data : bytes
        File contents.

    Returns
    -------
    list of tuple of (str, str)
        Field name and value, in file order, plus ``("<body>", ...)`` last when
        a body is present.
    """
    text = data.decode("utf-8", "replace")
    header, separator, body = text.partition("\n\n")
    fields: List[Tuple[str, str]] = []
    current: Optional[str] = None
    for line in header.splitlines():
        if line[:1] in (" ", "\t") and current is not None:
            name, value = fields[-1]
            fields[-1] = (name, value + "\n" + line.strip())
            continue
        name, delimiter, value = line.partition(":")
        if not delimiter:
            continue
        current = name.strip()
        fields.append((current, value.strip()))
    if separator and body.strip():
        fields.append((BODY_FIELD, body))
    return fields


def compare_metadata(
    archive: str, member: str, left: bytes, right: bytes
) -> List[Difference]:
    """Compare two metadata files field by field.

    Repeated fields are compared as a multiset of field/value pairs, so that
    reordering a block of ``Classifier`` lines reports nothing and dropping one
    reports exactly one difference.

    Parameters
    ----------
    archive : str
        ``wheel`` or ``sdist``.
    member : str
        Path of the metadata file inside that archive, which becomes part of the
        key so that an sdist's two ``PKG-INFO`` files stay distinguishable.
    left, right : bytes
        The two files.

    Returns
    -------
    list of Difference
        One per added or removed field/value pair, sorted by key.
    """
    differences = []
    before = parse_metadata(left)
    after = parse_metadata(right)

    # The long description is one enormous singleton field, so the multiset
    # comparison below would report it as a removal plus an addition whose
    # truncated previews are identical -- the reader learns only that README.md
    # changed, not how. Pair it up and diff it instead.
    bodies = tuple(
        [value for name, value in side if name == BODY_FIELD]
        for side in (before, after)
    )
    if all(bodies):
        before = [pair for pair in before if pair[0] != BODY_FIELD]
        after = [pair for pair in after if pair[0] != BODY_FIELD]
        if bodies[0] != bodies[1]:
            differences.append(
                Difference(
                    "{}:changed:{}#{}".format(archive, member, BODY_FIELD),
                    describe_change(
                        "{}#{}".format(member, BODY_FIELD),
                        bodies[0][0].encode("utf-8"),
                        bodies[1][0].encode("utf-8"),
                    ),
                )
            )

    for action, missing_from, pairs in (
        ("removed", after, before),
        ("added", before, after),
    ):
        remaining = list(missing_from)
        for name, value in pairs:
            if (name, value) in remaining:
                remaining.remove((name, value))
                continue
            shown = value if len(value) <= 120 else value[:117] + "..."
            differences.append(
                Difference(
                    "{}:{}:{}#{}".format(archive, action, member, name),
                    "{} {} from {}: {}".format(action, name, member, shown),
                )
            )
    return sorted(differences)


def compare_members(
    scope: str, left: Dict[str, bytes], right: Dict[str, bytes]
) -> List[Difference]:
    """Compare two archives' members by name and then by content.

    Parameters
    ----------
    scope : str
        The archive these members came from, ``wheel`` or ``sdist``.
    left, right : dict of str to bytes
        Member maps from :func:`read_wheel` or :func:`read_sdist`.

    Returns
    -------
    list of Difference
        Removals, additions, content changes, and field-level metadata
        differences, sorted by key.
    """
    differences = []
    for name in sorted(set(left) - set(right)):
        differences.append(
            Difference(
                "{}:removed:{}".format(scope, name),
                "removed {} ({} bytes)".format(name, len(left[name])),
            )
        )
    for name in sorted(set(right) - set(left)):
        differences.append(
            Difference(
                "{}:added:{}".format(scope, name),
                "added {} ({} bytes)".format(name, len(right[name])),
            )
        )
    for name in sorted(set(left) & set(right)):
        if left[name] == right[name]:
            continue
        if posixpath.basename(name) in METADATA_NAMES:
            differences.extend(compare_metadata(scope, name, left[name], right[name]))
            continue
        differences.append(
            Difference(
                "{}:changed:{}".format(scope, name),
                describe_change(name, left[name], right[name]),
            )
        )
    return sorted(differences)


def describe_change(name: str, left: bytes, right: bytes) -> str:
    """Describe how one member's contents changed.

    Parameters
    ----------
    name : str
        Member path, used as the diff's label.
    left, right : bytes
        The two versions.

    Returns
    -------
    str
        A unified diff for text, or a size report for binary.
    """
    heading = "changed {} ({} -> {} bytes)".format(name, len(left), len(right))
    if not (is_text(left) and is_text(right)):
        return heading + " [binary]"
    diff = list(
        difflib.unified_diff(
            left.decode("utf-8", "replace").splitlines(),
            right.decode("utf-8", "replace").splitlines(),
            fromfile="a/" + name,
            tofile="b/" + name,
            lineterm="",
        )
    )
    if len(diff) > MAX_DIFF_LINES:
        diff = diff[:MAX_DIFF_LINES] + [
            "... {} more diff lines".format(len(diff) - MAX_DIFF_LINES)
        ]
    return "\n".join([heading] + ["    " + line for line in diff])


def compare(before: Path, after: Path) -> List[Difference]:
    """Compare the wheel and sdist in two directories.

    Parameters
    ----------
    before, after : pathlib.Path
        Directories each holding exactly one wheel and one sdist.

    Returns
    -------
    list of Difference
        Every difference found, sorted by key.
    """
    differences = compare_members(
        "wheel",
        read_wheel(find_one(before, ".whl")),
        read_wheel(find_one(after, ".whl")),
    )
    differences.extend(
        compare_members(
            "sdist",
            read_sdist(find_one(before, ".tar.gz")),
            read_sdist(find_one(after, ".tar.gz")),
        )
    )
    return sorted(differences)


def partition(
    differences: Sequence[Difference], expected: Sequence[str]
) -> Tuple[List[Difference], List[Difference], List[str]]:
    """Split differences into expected and unexpected, and find unused patterns.

    Parameters
    ----------
    differences : sequence of Difference
        Every difference found.
    expected : sequence of str
        Shell-glob patterns matched against each difference's key.

    Returns
    -------
    tuple
        Accepted differences, unexpected differences, and the patterns that
        matched nothing.
    """
    accepted, unexpected = [], []
    used = set()
    for difference in differences:
        hits = [p for p in expected if fnmatch.fnmatchcase(difference.key, p)]
        if hits:
            used.update(hits)
            accepted.append(difference)
        else:
            unexpected.append(difference)
    unused = [p for p in expected if p not in used]
    return accepted, unexpected, unused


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
    parser = argparse.ArgumentParser(
        description="Compare two built distributions and report every difference."
    )
    parser.add_argument("before", type=Path, help="directory holding the older build")
    parser.add_argument("after", type=Path, help="directory holding the newer build")
    parser.add_argument(
        "--expect",
        action="append",
        default=[],
        metavar="GLOB",
        help="accept differences whose key matches this glob; repeatable",
    )
    parser.add_argument(
        "--keys-only",
        action="store_true",
        help="print only the keys, one per line, for scripting",
    )
    return parser.parse_args(list(argv))


def main(argv: Sequence[str]) -> int:
    """Compare two distribution directories.

    Parameters
    ----------
    argv : sequence of str
        Arguments, excluding the program name.

    Returns
    -------
    int
        0 when every difference was expected and every expectation occurred,
        1 otherwise.
    """
    args = parse_args(argv)
    differences = compare(args.before, args.after)
    accepted, unexpected, unused = partition(differences, args.expect)

    if args.keys_only:
        for difference in differences:
            print(difference.key)
    else:
        for heading, group in (("expected", accepted), ("UNEXPECTED", unexpected)):
            for difference in group:
                print("{:10s} {}".format(heading, difference.key))
                for line in difference.detail.splitlines():
                    print("           {}".format(line))
        for pattern in unused:
            print("{:10s} {}".format("NOT SEEN", pattern))

    print("")
    print(
        "differences {} | expected {} | unexpected {} | unmet expectations {}".format(
            len(differences), len(accepted), len(unexpected), len(unused)
        )
    )
    return 1 if (unexpected or unused) else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
