"""Build the reference guide set the score vectors are captured over.

Issue #13, action 13.3. The set is produced by driving CRISPR-HAWK's own search
path - ``construct_regions`` -> ``reconstruct_haplotypes`` -> ``encode_pam`` ->
``encode_haplotypes`` -> ``guides_search`` -> ``annotate_guides`` - and stopping
exactly where ``scoring_guides`` would be called. The guides are therefore the
same objects production hands to the scorers, not reconstructions of them.

Annotation is part of the path, not an optional extra
-----------------------------------------------------
``annotate_guides`` (``crisprhawk.py:130``) runs *before* ``scoring_guides``
(``:131``) and calls ``reverse_guides`` (``annotation.py:47``), which reverse-
complements every guide on the reverse strand. A set built from ``guides_search``
alone holds minus-strand guides in reference orientation - for the BCL11A guide
at chr2:60495261 that is ``GTGATAAAAGCAACTGTTAG``/``CCT`` where the scorers are
handed ``CTAACAGTTGCTTTTATCAC``/``AGG`` - so roughly half of every Cas9 vector
would be captured on the wrong strand. Azimuth, RS3 and PLM-CRISPR accept any
sequence of the right length and would score it silently; only CRISPRon, which
re-scans the submitted 30-mer for its PAM, refuses outright. Annotation also
narrows ``Guide.variants`` from the haplotype's variants to the guide's own, and
sets allele frequencies and GC content.

Why not synthesise the guides
-----------------------------
``_extract_guide_sequences`` (``scoring.py:65``) slices ``sequence[6:-7]`` and
``_extract_guide_sequences_sgdesigner`` (``:83``) slices ``sequence[10:-7]``.
Both depend on ``GUIDESEQPAD = 10`` and on the guide carrying its flanks. A set
built from bare 30-mers could not detect a change to either slice, and could not
reproduce the haplotype grouping that CFD-on and Elevation-on depend on.

Why the search is run six times
-------------------------------
One configuration cannot reach every branch. The six below are all real
searches over the same locus and the same variant panel, so the whole set stays
reproducible and citable; see ``tests/REFERENCE.md`` for what they still miss.

Reproducibility
---------------
Re-running the builder reproduces ``guides.tsv`` byte for byte.

This module normalises nothing. Three fields used to vary between runs -
``samples``, ``variants`` and ``hapid`` - and the first attempt at this action
sorted them here. That was the wrong layer: the same three appear in production's
own reports, so two identical runs of ``crisprhawk search`` produced reports that
differed. They are now ordered where they are built:

``samples``
    ``_collapse_haplotypes`` (``haplotypes.py``) joined a *set* of per-haplotype
    strings, so the order followed set iteration and one haplotype's members
    nested inside another's. It now flattens to individual samples and sorts
    them lexicographically.
``variants``
    Same site, same defect. It now flattens and sorts by genomic position. The
    ``Guide.variants`` setter then orders by the guide's own reading direction -
    ascending position on ``+``, descending on ``-`` - which also covers the
    rewrite ``annotate_guides`` performs when it narrows the haplotype's variants
    to the guide's own. Because the set is captured *after* annotation, every id
    in ``variants`` lies inside the guide, so "position of appearance in the
    guide" is literal for all of them.
``hapid``
    ``generate_haplotype_ids`` drew eight random characters and assigned them in
    set iteration order. It now derives the ID from the haplotype's samples and
    variants, so guides sharing a haplotype still share an ID and the same input
    always yields the same IDs.

``afs`` leads with the variants ``variants`` lists, in that order, so the *n*-th
frequency belongs to the *n*-th variant. It is not truncated to them:
``_annotate_variants`` narrows ``Guide.variants`` to the guide's own variants but
leaves ``Guide.afs`` holding the whole haplotype's, so rows on a haplotype whose
other variants fall in the flanking context carry extra trailing entries.
``check_guides`` restates all of these as assertions, so a regression in
``haplotypes.py`` or ``guide.py`` fails here.

Usage
-----
::

    conda run -n crisprhawk-dev python tests/reference/guides.py \\
        --fasta-dir /path/to/dir/holding/chr2.fa
    conda run -n crisprhawk-dev python tests/reference/guides.py --check
"""

import argparse
import hashlib
import json
import os
import sys
import tempfile
from typing import Dict, Iterable, List, NamedTuple, Optional, Sequence, Tuple

from crisprhawk.annotation import annotate_guides
from crisprhawk.crisprhawk import encode_haplotypes, encode_pam, guides_search
from crisprhawk.crisprhawk_argparse import CrisprHawkSearchInputArgs
from crisprhawk.guide import GUIDESEQPAD, Guide
from crisprhawk.haplotypes import HAPIDPREFIX, reconstruct_haplotypes
from crisprhawk.utils import sort_variant_ids
from crisprhawk.region_constructor import construct_regions
from crisprhawk.__main__ import create_parser_crisprhawk

#: Where the guide set lives, relative to the repository root.
DEFAULT_GUIDES = "tests/data/reference/guides.tsv"

#: Region and variant panel every configuration searches: the BCL11A +58
#: erythroid enhancer, and the 1000 Genomes GRCh38 2019 slice over it. Both are
#: committed, so only the FASTA has to be supplied from outside.
DEFAULT_REGIONS = "benchmark/regions/bcl11a.bed"
DEFAULT_VCFS = "benchmark/variants/1000G"

#: Characters of the blake2b digest used for a row key. 12 hex characters over a
#: few thousand rows leaves collision probability negligible, and the builder
#: asserts uniqueness anyway.
_KEY_WIDTH = 12

#: Columns of guides.tsv, in order. Everything ``Guide.__init__`` needs, so a
#: capture can rebuild the objects without the genome; plus the three derived
#: strings, so the slicing in scoring.py is pinned independently of the scores.
COLUMNS = (
    "ref_id",
    "config",
    "chrom",
    "start",
    "stop",
    "direction",
    "right",
    "guidelen",
    "pamlen",
    "samples",
    "variants",
    "afs",
    "hapid",
    "sequence",
    "posmap",
    "guide",
    "pam",
    "guidepam",
    "score_context",
    "sgdesigner_context",
)


class Config(NamedTuple):
    """One search the guide set is built from.

    Attributes
    ----------
    name : str
        Short label, recorded in the ``config`` column.
    pam : str
        PAM passed to ``-p``.
    guidelen : int
        Spacer length passed to ``-g``.
    right : bool
        Whether guides sit downstream of the PAM (``--right``).
    reaches : str
        What this configuration contributes that the others do not.
    """

    name: str
    pam: str
    guidelen: int
    right: bool
    reaches: str


#: The four searches. The reference-only runs in ``benchmark/CAS9`` and
#: ``benchmark/CPF1`` are deliberately absent: their guides are a strict subset
#: of the variant-aware runs' REF rows.
CONFIGS: Tuple[Config, ...] = (
    Config(
        "cas9_ngg_20",
        "NGG",
        20,
        False,
        "SpCas9 with a 20 nt spacer; 20 + 3 == 23 puts it on the Elevation gate, "
        "and it is the only configuration that reaches Azimuth, RS3, PLM-CRISPR, "
        "CRISPRon, sgDesigner, CFD-on and Elevation-on at once",
    ),
    Config(
        "cpf1_tttv_23",
        "TTTV",
        23,
        True,
        "Cas12a with the PAM upstream; 23 + 4 == 27 puts it off the Elevation "
        "gate, and it is the only configuration that reaches DeepCpf1",
    ),
    Config(
        "xcas9_ngn_20",
        "NGN",
        20,
        False,
        "xCas9, the only configuration that is not SpCas9 or Cas12a. NGG and NRG "
        "are both in SPCAS9PAM (pam.py:35), so every other Cas9 configuration "
        "resolves to cas_system 3 and PLM-CRISPR only ever loads SpCas9.esm.pt; "
        "this one resolves to 4 and loads xCas9.esm.pt (_CAS_CONFIG). NGN also "
        "resolves to 16 concrete PAMs, more than any other configuration here",
    ),
    Config(
        "cas9_nrg_20",
        "NRG",
        20,
        False,
        "a degenerate run PAM, so per-row PAM resolution is exercised: NGG alone "
        "yields one concrete PAM class and cannot detect a resolution error",
    ),
    Config(
        "cpf1_tttn_23",
        "TTTN",
        23,
        True,
        "a degenerate Cas12a run PAM, the counterpart of cas9_nrg_20: TTTV "
        "resolves to three concrete PAMs and TTTN to four, so a resolution "
        "error that only shows on TTTT is reachable",
    ),
    Config(
        "cas9_ngg_21",
        "NGG",
        21,
        False,
        "a 21 nt spacer, so 21 + 3 != 23 and the context handed to Azimuth and "
        "RS3 is 31 nt rather than 30. This is defect #24: RS3 raises, Azimuth "
        "silently mis-featurises because predict() defaults to pam_audit=False "
        "and length_audit=False. The reference set records both behaviours",
    ),
)


def repo_root() -> str:
    """Return the repository root, from this file's location.

    Returns
    -------
    str
        Absolute path two directories above ``tests/reference``.
    """
    here = os.path.abspath(os.path.dirname(__file__))
    return os.path.dirname(os.path.dirname(here))


def build_args(
    config: Config, fasta_dir: str, regions: str, vcfs: str, outdir: str
) -> CrisprHawkSearchInputArgs:
    """Parse a search command line exactly as the CLI would.

    Going through the real parser rather than assembling a namespace keeps the
    guide set honest: every default, validation and cross-check the CLI applies
    is applied here too.

    Parameters
    ----------
    config : Config
        The search to build.
    fasta_dir : str
        Directory holding the chromosome FASTA and its index.
    regions : str
        BED file of regions to search.
    vcfs : str
        Directory holding the variant panel.
    outdir : str
        Scratch output directory; nothing is written to it before scoring.

    Returns
    -------
    CrisprHawkSearchInputArgs
        Validated arguments for this search.
    """
    parser = create_parser_crisprhawk()
    argv = [
        "search",
        "-f",
        fasta_dir,
        "-r",
        regions,
        "-p",
        config.pam,
        "-g",
        str(config.guidelen),
        "-v",
        vcfs,
        "-o",
        outdir,
        "--verbosity",
        "0",
    ]
    if config.right:
        argv.append("--right")
    return CrisprHawkSearchInputArgs(parser.parse_args(argv), parser)


def search_guides(config: Config, args: CrisprHawkSearchInputArgs) -> List[Guide]:
    """Run the production search path and return the guides it yields.

    This is ``crisprhawk_search`` (``crisprhawk.py:118``) with scoring, off-target
    search and reporting removed, stopping where ``scoring_guides`` would be
    called. Annotation is *not* removed: it reverse-complements the minus-strand
    guides and narrows each guide's variants, so the scorers never see an
    unannotated guide.

    Parameters
    ----------
    config : Config
        The search being run; used only for its ``right`` flag via *args*.
    args : CrisprHawkSearchInputArgs
        Validated arguments from :func:`build_args`.

    Returns
    -------
    list of Guide
        Every guide, across every region, in search order.
    """
    regions = construct_regions(args.fastas, args.bedfile, args.verbosity, args.debug)
    haplotypes, variants_present, phased = reconstruct_haplotypes(regions, args)
    pam = encode_pam(args.pam, args.right, args.verbosity, args.debug)
    bits = encode_haplotypes(haplotypes, args)
    by_region = guides_search(pam, haplotypes, bits, variants_present, phased, args)
    by_region = annotate_guides(by_region, args)
    return [guide for region in by_region for guide in by_region[region]]


def stable_fields(config: Config, guide: Guide, chrom: str) -> Tuple[str, ...]:
    """Return the fields of *guide* that do not change between runs.

    ``hapid`` is excluded: it is regenerated on every search, and
    ``Guide.guide_id`` embeds it, so neither can key a committed row.

    Parameters
    ----------
    config : Config
        The configuration the guide came from.
    guide : Guide
        The guide.
    chrom : str
        Contig name.

    Returns
    -------
    tuple of str
        The fields a row key is derived from.
    """
    return (
        config.name,
        chrom,
        str(guide.start),
        str(guide.stop),
        str(guide.strand),
        guide.sequence,
        guide.samples,
        guide.variants,
    )


def assign_keys(pairs: Sequence[Tuple[Config, Guide, str]]) -> Dict[int, str]:
    """Give every guide a short key that is stable across runs.

    Guides that agree on every stable field but sit on different haplotypes do
    occur - production's report collapses them into one row with a joined
    ``haplotype_id``. They cannot be told apart by content, so they are
    distinguished by their rank within the group, assigned in sorted order.

    Parameters
    ----------
    pairs : sequence of (Config, Guide, str)
        The guides, with their configuration and contig.

    Returns
    -------
    dict
        Maps ``id(guide)`` to its key.
    """
    groups: Dict[Tuple[str, ...], List[int]] = {}
    order = sorted(range(len(pairs)), key=lambda i: stable_fields(*pairs[i]))
    for i in order:
        groups.setdefault(stable_fields(*pairs[i]), []).append(i)
    keys: Dict[int, str] = {}
    for fields, members in groups.items():
        digest = hashlib.blake2b(
            "\x1f".join(fields).encode("utf-8"), digest_size=_KEY_WIDTH
        ).hexdigest()[:_KEY_WIDTH]
        for rank, i in enumerate(members):
            suffix = "" if len(members) == 1 else f".{rank}"
            keys[i] = f"{digest}{suffix}"
    return keys


def order_samples(value: str) -> str:
    """Return *value* as ``_collapse_haplotypes`` is expected to have ordered it.

    Used only by :func:`check_guides`, to assert that production still emits a
    lexicographically ordered samples field. This is a restatement of the
    invariant, not a normalisation: the builder writes whatever the search gave
    it, so a regression in ``haplotypes.py`` surfaces here rather than being
    quietly papered over.

    Parameters
    ----------
    value : str
        A committed ``samples`` value.

    Returns
    -------
    str
        The same members in lexicographic order.
    """
    return ",".join(sorted(value.split(","))) if "," in value else value


def order_variants(value: str, direction: int) -> str:
    """Return *value* as the ``Guide.variants`` setter is expected to have ordered it.

    As with :func:`order_samples`, this asserts an invariant rather than imposing
    one, and it defers to ``crisprhawk.utils.sort_variant_ids`` so the two cannot
    drift apart.

    Parameters
    ----------
    value : str
        A committed ``variants`` value.
    direction : int
        ``0`` forward, ``1`` reverse.

    Returns
    -------
    str
        The same IDs in the order the guide reads.
    """
    if "," not in value:
        return value
    return ",".join(sort_variant_ids(value.split(","), reverse=direction == 1))


def order_afs(afs: Dict[str, float], variants: str) -> Dict[str, float]:
    """Reorder allele frequencies to match the variants field.

    ``afs`` is keyed by variant id. Annotation narrows ``Guide.variants`` to the
    guide's own variants but leaves ``afs`` holding the haplotype's, so the
    mapping is written leading with the ids ``variants`` lists, in that order,
    followed by any the guide does not span. Reading the file, the *n*-th
    frequency therefore belongs to the *n*-th variant.

    Parameters
    ----------
    afs : dict
        Allele frequencies, keyed by variant id.
    variants : str
        The already-normalised variants field.

    Returns
    -------
    dict
        The same mapping, in the order *variants* lists.
    """
    if not afs:
        return {}
    ordered = {vid: afs[vid] for vid in variants.split(",") if vid in afs}
    ordered.update({vid: af for vid, af in afs.items() if vid not in ordered})
    return ordered


#: Written in the posmap column when the map is the contiguous run that the
#: guide's start and geometry already imply.
_POSMAP_CONTIGUOUS = "+"


def encode_posmap(positions: Sequence[int], start: int) -> str:
    """Compress a guide's position map.

    Parameters
    ----------
    positions : sequence of int
        Genomic positions, in index order.
    start : int
        The guide's start, which is always ``positions[0]``.

    Returns
    -------
    str
        :data:`_POSMAP_CONTIGUOUS` for a contiguous run, otherwise the offsets
        from *start*, comma separated.
    """
    if list(positions) == list(range(start, start + len(positions))):
        return _POSMAP_CONTIGUOUS
    return ",".join(str(position - start) for position in positions)


def decode_posmap(encoded: str, start: int, length: int) -> List[int]:
    """Expand what :func:`encode_posmap` wrote.

    Parameters
    ----------
    encoded : str
        The committed value.
    start : int
        The guide's start.
    length : int
        ``guidelen + pamlen``, the number of entries expected.

    Returns
    -------
    list of int
        Genomic positions, in index order.
    """
    if encoded == _POSMAP_CONTIGUOUS:
        return list(range(start, start + length))
    return [start + int(offset) for offset in encoded.split(",")]


def to_row(config: Config, guide: Guide, chrom: str, ref_id: str) -> Dict[str, str]:
    """Flatten a guide into the committed columns.

    ``posmap`` is written compactly. Its keys are always
    ``0..guidelen + pamlen - 1`` and ``posmap[0]`` is always ``start``, so a
    contiguous map carries no information beyond the geometry and is written as
    ``+``. Only the 9 % of guides whose map is not contiguous - an insertion
    repeats a genomic position, a deletion skips one - need their offsets from
    ``start``, and those are one or two digits each. Writing the positions out
    in full instead costs 31 % of the file for nothing.

    ``samples``, ``variants`` and ``hapid`` are written exactly as the search
    produced them: ``haplotypes.py`` and the ``Guide.variants`` setter already
    order them, so no row carries a run-local ordering. Only ``afs`` is rewritten
    here, to lead with the ids ``variants`` lists. See this module's docstring.

    Parameters
    ----------
    config : Config
        The configuration the guide came from.
    guide : Guide
        The guide.
    chrom : str
        Contig name.
    ref_id : str
        The row's stable key.

    Returns
    -------
    dict
        One value per entry of :data:`COLUMNS`.
    """
    positions = [guide.posmap[i] for i in sorted(guide.posmap)]
    assert positions[0] == guide.start, "posmap no longer starts at the guide start"
    return {
        "ref_id": ref_id,
        "config": config.name,
        "chrom": chrom,
        "start": str(guide.start),
        "stop": str(guide.stop),
        "direction": str(guide.strand),
        "right": "1" if guide.right else "0",
        "guidelen": str(guide.guidelen),
        "pamlen": str(guide.pamlen),
        "samples": guide.samples,
        "variants": guide.variants,
        "afs": json.dumps(order_afs(guide.afs, guide.variants), separators=(",", ":")),
        "hapid": guide.hapid,
        "sequence": guide.sequence,
        "posmap": encode_posmap(positions, guide.start),
        "guide": guide.guide,
        "pam": guide.pam,
        "guidepam": guide.guidepam,
        "score_context": guide.sequence[(GUIDESEQPAD - 4) : (-GUIDESEQPAD + 3)].upper(),
        "sgdesigner_context": guide.sequence[GUIDESEQPAD : (-GUIDESEQPAD + 3)].upper(),
    }


def guide_from_row(row: Dict[str, str]) -> Guide:
    """Rebuild the ``Guide`` a row was written from.

    This is how every capture gets its inputs: ``guides.tsv`` is committed, the
    chromosome FASTA is not, so the captures must not depend on re-running the
    search.

    Parameters
    ----------
    row : dict
        One parsed row of ``guides.tsv``.

    Returns
    -------
    Guide
        An object equal in every field the scorers read.
    """
    positions = decode_posmap(
        row["posmap"], int(row["start"]), int(row["guidelen"]) + int(row["pamlen"])
    )
    return Guide(
        int(row["start"]),
        int(row["stop"]),
        row["sequence"],
        int(row["guidelen"]),
        int(row["pamlen"]),
        int(row["direction"]),
        row["samples"],
        row["variants"],
        {k: float(v) for k, v in json.loads(row["afs"]).items()},
        dict(enumerate(positions)),
        False,
        row["right"] == "1",
        row["hapid"],
    )


def read_guides(path: str) -> List[Dict[str, str]]:
    """Read ``guides.tsv``, skipping its comment header.

    Parameters
    ----------
    path : str
        Absolute path to the file.

    Returns
    -------
    list of dict
        One dict per row, keyed by :data:`COLUMNS`.
    """
    rows: List[Dict[str, str]] = []
    with open(path, encoding="utf-8") as handle:
        header: Optional[List[str]] = None
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if header is None:
                header = fields
                continue
            rows.append(dict(zip(header, fields)))
    return rows


def build_header(rows: Sequence[Dict[str, str]]) -> List[str]:
    """Compose the comment header of ``guides.tsv``.

    Parameters
    ----------
    rows : sequence of dict
        The rows that will follow it.

    Returns
    -------
    list of str
        Comment lines, without trailing newlines.
    """
    lines = [
        "# CRISPR-HAWK reference vectors - guide set (issue #13, action 13.3)",
        "#",
        "# Built by driving the production search path over the BCL11A +58 erythroid",
        "# enhancer, chr2:60495215-60496479 (hg38), with the 1000 Genomes GRCh38 2019",
        f"# panel: {DEFAULT_REGIONS}, {DEFAULT_VCFS}.",
        "#",
        f"# rows: {len(rows)}",
        "#",
    ]
    for config in CONFIGS:
        count = sum(1 for row in rows if row["config"] == config.name)
        lines.append(
            f"#   {config.name}: {count} guides - "
            f"-p {config.pam} -g {config.guidelen}"
            f"{' --right' if config.right else ''}"
        )
        lines += [f"#     {part}" for part in _wrap(config.reaches)]
    lines += [
        "#",
        "# Rebuilding this file reproduces it byte for byte. Nothing here is",
        "# normalised by the builder: samples, variants, afs and hapid are written",
        "# exactly as the search produced them. Their ordering is production's,",
        "# fixed in haplotypes.py (_collapse_haplotypes, generate_haplotype_ids)",
        "# and in the Guide.variants setter:",
        "#",
        "#   samples  - lexicographic order.",
        "#   variants - the order the guide reads: ascending genomic position on",
        "#              the + strand, descending on the - strand, since a reverse-",
        "#              strand guide is reverse-complemented and its first base is",
        "#              the highest coordinate. afs leads with the same ids in the",
        "#              same order, so the n-th frequency belongs to the n-th",
        "#              variant.",
        "#   hapid    - derived from the haplotype's samples and variants, so the",
        "#              same input always yields the same IDs. Guides sharing a",
        "#              haplotype share an ID.",
        "#",
        "# These rows hold the guides as annotate_guides returns them, the objects",
        "# scoring_guides is handed: minus-strand guides are reverse-complemented",
        "# and variants is the guide's OWN list, not the haplotype's. afs is not",
        "# narrowed with it, so a row can carry trailing frequencies for variants",
        "# that fall in the flanking context.",
        "#",
        "# ref_id, not Guide.guide_id, keys a row: guide_id embeds hapid.",
        "#",
        "# score_context is sequence[6:-7] and sgdesigner_context is sequence[10:-7],",
        "# the slices scoring.py:65 and :83 take. They are committed so that a change",
        "# to either slice is caught by this file rather than by a score moving.",
        "#",
        "# Verify:",
        "#   conda run -n crisprhawk-dev python tests/reference/guides.py --check",
        "#",
    ]
    return lines


def _wrap(text: str, width: int = 74) -> List[str]:
    """Wrap *text* for the comment header.

    Parameters
    ----------
    text : str
        The text to wrap.
    width : int, optional
        Maximum line width.

    Returns
    -------
    list of str
        Wrapped lines.
    """
    import textwrap

    return textwrap.wrap(text, width=width)


def collect(fasta_dir: str, regions: str, vcfs: str) -> List[Dict[str, str]]:
    """Run every configuration and flatten the guides into rows.

    Parameters
    ----------
    fasta_dir : str
        Directory holding the chromosome FASTA and its index.
    regions : str
        BED file of regions to search.
    vcfs : str
        Directory holding the variant panel.

    Returns
    -------
    list of dict
        Rows, grouped by configuration and sorted within each group.

    Raises
    ------
    AssertionError
        If two rows end up with the same key.
    """
    pairs: List[Tuple[Config, Guide, str]] = []
    with tempfile.TemporaryDirectory(prefix="crisprhawk-refguides-") as outdir:
        for config in CONFIGS:
            args = build_args(config, fasta_dir, regions, vcfs, outdir)
            guides = search_guides(config, args)
            chrom = os.path.basename(args.bedfile)
            with open(args.bedfile, encoding="utf-8") as handle:
                chrom = handle.readline().split("\t")[0]
            sys.stdout.write(f"  {config.name}: {len(guides)} guides\n")
            pairs += [(config, guide, chrom) for guide in guides]
    keys = assign_keys(pairs)
    rows = [
        to_row(config, guide, chrom, keys[i])
        for i, (config, guide, chrom) in enumerate(pairs)
    ]
    assert len({row["ref_id"] for row in rows}) == len(rows), "duplicate ref_id"
    order = {config.name: i for i, config in enumerate(CONFIGS)}
    rows.sort(key=lambda r: (order[r["config"]], r["ref_id"]))
    return rows


def write_guides(path: str, rows: Sequence[Dict[str, str]]) -> None:
    """Write the guide set.

    Parameters
    ----------
    path : str
        Absolute path to write to.
    rows : sequence of dict
        The rows to write.
    """
    os.makedirs(os.path.dirname(path), exist_ok=True)
    lines = build_header(rows)
    lines.append("\t".join(COLUMNS))
    lines += ["\t".join(row[column] for column in COLUMNS) for row in rows]
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("\n".join(lines) + "\n")


def check_guides(path: str) -> int:
    """Verify the committed guide set is internally consistent.

    Every row is rebuilt into a ``Guide`` and the derived columns are recomputed
    from it, so a hand-edit that breaks the relationship between ``sequence``,
    ``guide``, ``pam`` and the two slices is caught. The branch coverage each
    configuration was added for is asserted too.

    Parameters
    ----------
    path : str
        Absolute path to ``guides.tsv``.

    Returns
    -------
    int
        ``0`` if everything holds, ``1`` otherwise.
    """
    rows = read_guides(path)
    problems: List[str] = []
    if len({row["ref_id"] for row in rows}) != len(rows):
        problems.append("ref_id is not unique")
    for row in rows:
        guide = guide_from_row(row)
        for column, actual in (
            ("guide", guide.guide),
            ("pam", guide.pam),
            ("guidepam", guide.guidepam),
            (
                "score_context",
                guide.sequence[(GUIDESEQPAD - 4) : (-GUIDESEQPAD + 3)].upper(),
            ),
            (
                "sgdesigner_context",
                guide.sequence[GUIDESEQPAD : (-GUIDESEQPAD + 3)].upper(),
            ),
        ):
            if row[column] != actual:
                problems.append(
                    f"{row['ref_id']}: {column} is {row[column]!r}, "
                    f"rebuilding the guide gives {actual!r}"
                )
        if row["samples"] != order_samples(row["samples"]):
            problems.append(
                f"{row['ref_id']}: samples is not in lexicographic order - "
                "_collapse_haplotypes stopped ordering it"
            )
        if row["variants"] != order_variants(row["variants"], guide.strand):
            problems.append(
                f"{row['ref_id']}: variants is not in guide reading order - "
                "the Guide.variants setter stopped ordering it"
            )
        expected_afs = [] if row["variants"] == "NA" else row["variants"].split(",")
        afs_keys = list(json.loads(row["afs"]))
        if afs_keys[: len(expected_afs)] != expected_afs:
            problems.append(
                f"{row['ref_id']}: afs does not lead with the guide's own "
                "variants, in variants order"
            )
        elif not set(expected_afs).issubset(afs_keys):
            problems.append(
                f"{row['ref_id']}: afs has no frequency for every guide variant"
            )
        if not row["hapid"].startswith(HAPIDPREFIX):
            problems.append(
                f"{row['ref_id']}: hapid {row['hapid']!r} is not a derived identifier"
            )
        expected_len = guide.guidelen + guide.pamlen + 2 * GUIDESEQPAD
        if len(guide.sequence) != expected_len:
            problems.append(
                f"{row['ref_id']}: sequence is {len(guide.sequence)} nt, "
                f"expected {expected_len}"
            )
        if len(guide.posmap) != guide.guidelen + guide.pamlen:
            problems.append(f"{row['ref_id']}: posmap length does not match geometry")
        if guide.posmap[0] != guide.start:
            problems.append(f"{row['ref_id']}: posmap does not start at start")
    for config in CONFIGS:
        if not any(row["config"] == config.name for row in rows):
            problems.append(f"no rows for configuration {config.name}")
    for label, test in (
        ("a guide with no reference guide at its position", _has_orphan_group),
        ("an alternative guide", _has_alt),
        ("a reference guide", _has_ref),
        ("an indel-derived guide", _has_indel),
        ("both sides of the Elevation gate", _has_both_gate_sides),
        ("a degenerate run PAM", _has_degenerate_pam),
        ("a non-23 nt Cas9 geometry", _has_offgeometry),
    ):
        if not test(rows):
            problems.append(f"the guide set no longer contains {label}")
    if problems:
        sys.stderr.write("guide set check FAILED\n")
        for problem in problems:
            sys.stderr.write(f"  {problem}\n")
        return 1
    sys.stdout.write(f"all {len(rows)} guides consistent in {os.path.basename(path)}\n")
    return 0


def _has_ref(rows: Iterable[Dict[str, str]]) -> bool:
    """Whether any row is a reference guide."""
    return any(row["samples"] == "REF" for row in rows)


def _has_alt(rows: Iterable[Dict[str, str]]) -> bool:
    """Whether any row is an alternative guide."""
    return any(row["samples"] != "REF" for row in rows)


def _has_indel(rows: Iterable[Dict[str, str]]) -> bool:
    """Whether any row came from an insertion or deletion.

    An indel repeats or skips a genomic position, so its posmap is not the
    contiguous run a substitution produces and is written out explicitly.
    """
    return any(row["posmap"] != _POSMAP_CONTIGUOUS for row in rows)


def _has_orphan_group(rows: Iterable[Dict[str, str]]) -> bool:
    """Whether any position group lacks a reference guide.

    These are the rows that make ``cfdon`` return ``NaN``
    (``crisprhawk_scores.py:81``) and send ``elevationon`` down its ``NaN`` path.
    They arise from PAM-creating variants, where the guide exists only on an
    alternative haplotype.
    """
    rows = list(rows)
    groups: Dict[Tuple[str, str, str], bool] = {}
    for row in rows:
        key = (row["config"], row["start"], row["direction"])
        groups[key] = groups.get(key, False) or row["samples"] == "REF"
    return not all(groups.values())


def _has_both_gate_sides(rows: Iterable[Dict[str, str]]) -> bool:
    """Whether the set straddles the Elevation gate at ``scoring.py:858``."""
    sums = {int(row["guidelen"]) + int(row["pamlen"]) for row in rows}
    return 23 in sums and any(total != 23 for total in sums)


def _has_degenerate_pam(rows: Iterable[Dict[str, str]]) -> bool:
    """Whether any row came from a run PAM with more than one concrete form."""
    return any(row["config"] == "cas9_nrg_20" for row in rows)


def _has_offgeometry(rows: Iterable[Dict[str, str]]) -> bool:
    """Whether any Cas9 row has a spacer that is not 20 nt (defect #24)."""
    return any(int(row["guidelen"]) != 20 and int(row["pamlen"]) == 3 for row in rows)


def main(argv: Optional[List[str]] = None) -> int:
    """Build or check the reference guide set.

    Parameters
    ----------
    argv : list of str, optional
        Command-line arguments; ``sys.argv[1:]`` when omitted.

    Returns
    -------
    int
        Process exit status.
    """
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--fasta-dir",
        help="directory holding the chromosome FASTA and its .fai; required "
        "unless --check is given",
    )
    parser.add_argument("--regions", default=DEFAULT_REGIONS)
    parser.add_argument("--vcfs", default=DEFAULT_VCFS)
    parser.add_argument("--out", default=DEFAULT_GUIDES)
    parser.add_argument(
        "--check",
        action="store_true",
        help="verify the committed guide set instead of rebuilding it",
    )
    args = parser.parse_args(argv)
    repo = repo_root()
    target = args.out if os.path.isabs(args.out) else os.path.join(repo, args.out)
    if args.check:
        return check_guides(target)
    if not args.fasta_dir:
        parser.error("--fasta-dir is required when building the guide set")
    os.chdir(repo)
    rows = collect(args.fasta_dir, args.regions, args.vcfs)
    write_guides(target, rows)
    sys.stdout.write(f"{len(rows)} guides written to {args.out}\n")
    return check_guides(target)


if __name__ == "__main__":
    sys.exit(main())
