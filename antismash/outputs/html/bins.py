# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

"""Contig-to-bin TSV file parsing and per-bin summaries for the Genome Bins page."""

from collections import Counter
from dataclasses import dataclass, field
import logging
import math
import re
from typing import Any, Callable, Dict, Iterable, List, Optional, Set, Tuple

UNBINNED_LABEL = "Unbinned"
NO_QUALITY_LABEL = "No quality info"
TIER_HIGH = "High-quality"
TIER_MEDIUM = "Medium"
TIER_LOW = "Low"
TIERS = (TIER_HIGH, TIER_MEDIUM, TIER_LOW)

_RANK_PREFIX = re.compile(r"^[A-Za-z]__")


def quality_tier(completeness: Optional[float], contamination: Optional[float]) -> str:
    """Returns the quality tier of a bin, or an empty string if either value is missing."""
    if completeness is None or contamination is None:
        return ""
    if completeness >= 90 and contamination < 5:
        return TIER_HIGH
    if completeness >= 50 and contamination < 10:
        return TIER_MEDIUM
    return TIER_LOW


def taxonomy_ranks(lineage: str) -> List[str]:
    """Splits a ';'-separated lineage into its non-empty ranks, without
    GTDB-style prefixes such as 'p__'.
    """
    ranks = (_RANK_PREFIX.sub("", rank.strip()).strip() for rank in lineage.split(";"))
    return [rank for rank in ranks if rank]


def lowest_rank(lineage: str) -> str:
    """Returns the lowest non-empty rank of a lineage, or an empty string."""
    ranks = taxonomy_ranks(lineage)
    return ranks[-1] if ranks else ""


@dataclass
class BinInfo:
    """Optional per-bin values from the bins file."""
    completeness: Optional[float] = None
    contamination: Optional[float] = None
    taxonomy: str = ""
    extra: Dict[str, str] = field(default_factory=dict)

    @property
    def tier(self) -> str:
        """The bin's quality tier, or an empty string if unknown."""
        return quality_tier(self.completeness, self.contamination)


@dataclass
class BinsData:
    """The parsed bins file: contig to bin, and per-bin values."""
    contigs: Dict[str, str]
    bins: Dict[str, BinInfo]
    extra_columns: List[str] = field(default_factory=list)

    @classmethod
    def from_mapping(cls, mapping: Dict[str, str]) -> "BinsData":
        """Builds bins data from a plain contig to bin mapping."""
        return cls(dict(mapping), {name: BinInfo() for name in mapping.values()})

    def has_quality(self) -> bool:
        """Whether any bin has a quality tier."""
        return any(info.tier for info in self.bins.values())

    def has_taxonomy(self) -> bool:
        """Whether any bin has a taxonomy."""
        return any(info.taxonomy for info in self.bins.values())


_RECOGNISED_COLUMNS = ("contig", "bin", "completeness", "contamination", "taxonomy")


def _header_names(line: str) -> Optional[List[str]]:
    """Returns the column names if the line can be a header: it starts
    with '#' and has at least two tab-separated fields.
    """
    if not line.startswith("#"):
        return None
    names = [name.strip() for name in line[1:].strip().split("\t")]
    return names if len(names) >= 2 else None


def _header_problem(names: List[str]) -> str:
    """Returns an error if the header names only one of 'contig' and 'bin'."""
    lowered = [name.lower() for name in names]
    missing = [column for column in ("contig", "bin") if column not in lowered]
    if len(missing) == 1:
        return f"Bins file header is missing the '{missing[0]}' column"
    return ""


def check_bins_header(filepath: str) -> List[str]:
    """Checks the bins file header, so a broken one fails before the analysis runs."""
    with open(filepath, encoding="utf-8-sig") as handle:
        for line in handle:
            line = line.rstrip()
            if line:
                names = _header_names(line)
                problem = _header_problem(names) if names else ""
                return [problem] if problem else []
    return []


def _to_number(value: str) -> Optional[float]:
    try:
        number = float(value)
    except ValueError:
        return None
    return number if math.isfinite(number) else None


def _read_header(line: str, line_num: int) -> Optional[List[str]]:
    """Returns the column names if the first line is a header, with
    recognised names lowercased.
    """
    names = _header_names(line)
    if not names:
        return None
    problem = _header_problem(names)
    if problem:
        raise ValueError(problem)
    if "contig" not in [name.lower() for name in names]:
        logging.warning("Bins file line %d names neither 'contig' nor 'bin'; treated as a comment", line_num)
        return None
    return [name.lower() if name.lower() in _RECOGNISED_COLUMNS else name for name in names]


def _read_rows(handle: Iterable[str]) -> Tuple[List[Tuple[int, Dict[str, str]]], Optional[List[str]]]:
    """Reads the rows of a bins file as dictionaries keyed by column, with
    recognised column names lowercased, along with the header if there is one.
    """
    rows: List[Tuple[int, Dict[str, str]]] = []
    header: Optional[List[str]] = None
    ignored_extra = long_rows = 0
    first = True
    for line_num, line in enumerate(handle, 1):
        line = line.rstrip()
        if not line:
            continue
        if first:
            first = False
            header = _read_header(line, line_num)
        if line.startswith("#"):
            continue
        parts = [part.strip() for part in line.split("\t")]
        if header is None:
            if len(parts) < 2:
                logging.warning("Bins file line %d: expected 2 tab-separated columns, got %d; skipping",
                                line_num, len(parts))
                continue
            ignored_extra += len(parts) > 2
            rows.append((line_num, {"contig": parts[0], "bin": parts[1]}))
        elif len(parts) > len(header):
            long_rows += 1
        else:
            rows.append((line_num, dict(zip(header, parts + [""] * (len(header) - len(parts))))))
    if ignored_extra:
        logging.warning("Bins file: extra columns ignored on %d line(s); add a '#contig<TAB>bin<TAB>...' "
                        "header to use them", ignored_extra)
    if long_rows:
        logging.warning("Bins file: %d line(s) have more fields than the header; skipping", long_rows)
    return rows, header


def _bin_infos(values_by_bin: Dict[str, Dict[str, str]]) -> Dict[str, BinInfo]:
    """Builds each bin's info from its column values."""
    bins = {}
    non_numeric = 0
    for bin_name, values in values_by_bin.items():
        numbers: Dict[str, Optional[float]] = {}
        for name in ("completeness", "contamination"):
            value = values.pop(name, "")
            numbers[name] = _to_number(value)
            non_numeric += bool(value) and numbers[name] is None
        bins[bin_name] = BinInfo(taxonomy=values.pop("taxonomy", ""), extra=values, **numbers)
    if non_numeric:
        logging.warning("Bins file: %d non-numeric quality value(s) ignored", non_numeric)
    return bins


def parse_bins_file(filepath: str) -> BinsData:
    """Parse a TSV file mapping contig IDs to genome bin names.

    Without a header, the first two columns are contig and bin. An optional
    first line starting with '#' names the columns; 'contig' and 'bin' are
    then found by name, 'completeness', 'contamination' and 'taxonomy' are
    recognised, and any other column is kept as an extra per-bin value.
    Other lines starting with '#' are comments.

    Arguments:
        filepath: path to the TSV file

    Returns:
        the parsed BinsData
    """
    with open(filepath, encoding="utf-8-sig") as handle:
        rows, header = _read_rows(handle)
    mapping: Dict[str, str] = {}
    values: Dict[str, Dict[str, str]] = {}
    conflicts: Dict[str, Set[str]] = {}
    duplicates = 0
    for line_num, row in rows:
        contig_id, bin_name = row.pop("contig"), row.pop("bin")
        if not contig_id or not bin_name:
            logging.warning("Bins file line %d: empty contig ID or bin name; skipping", line_num)
            continue
        if contig_id in mapping:
            duplicates += 1
            continue
        mapping[contig_id] = bin_name
        values.setdefault(bin_name, {})
        for name, value in row.items():
            if value and values[bin_name].setdefault(name, value) != value:
                conflicts.setdefault(name, set()).add(bin_name)
    if duplicates:
        logging.warning("Bins file: %d contig(s) listed more than once; kept the first bin for each",
                        duplicates)
    for name, conflicting in conflicts.items():
        logging.warning("Bins file: %d bin(s) have differing '%s' values; kept the first", len(conflicting), name)
    return BinsData(mapping, _bin_infos(values),
                    [name for name in header or [] if name not in _RECOGNISED_COLUMNS])


def get_bin(bins_mapping: Dict[str, str], record_id: str, original_id: Optional[str]) -> str:
    """Returns the bin for a record, trying its ID first and then the ID it
    had before antiSMASH renamed it, or an empty string if it is unbinned.
    """
    if record_id in bins_mapping:
        return bins_mapping[record_id]
    if original_id:
        return bins_mapping.get(original_id, "")
    return ""


def count_unmatched_contigs(bins_mapping: Dict[str, str], known_ids: Iterable[str],
                            normalise: Optional[Callable[[str], str]] = None) -> int:
    """Returns the number of contigs in the bin mapping that are not in known_ids.

    Arguments:
        bins_mapping: mapping of contig_id to bin name
        known_ids: record IDs of the input
        normalise: optional function giving the form a contig ID takes in
                   known_ids, e.g. with invalid characters stripped

    Returns:
        the number of unmatched contigs
    """
    known = set(known_ids)
    unmatched = 0
    for contig_id in bins_mapping:
        if contig_id in known or (normalise is not None and normalise(contig_id) in known):
            continue
        unmatched += 1
    return unmatched


def load_bins_mapping(filepath: str, known_ids: Iterable[str],
                      normalise: Optional[Callable[[str], str]] = None) -> Optional[BinsData]:
    """Parse the bins file, if one was given, warning about any contigs in it
    that are not among the input's record IDs.

    Arguments:
        filepath: path to the TSV file, or an empty string if none was given
        known_ids: record IDs of the input, both current and original
        normalise: optional function giving the form a contig ID takes in known_ids

    Returns:
        the parsed bins file, or None if no file was given
    """
    if not filepath:
        return None
    bins = parse_bins_file(filepath)
    unmatched = count_unmatched_contigs(bins.contigs, known_ids, normalise)
    if unmatched:
        logging.warning("%d contigs in the bin file were not found in the input "
                        "(shorter than --minlength or absent)", unmatched)
    return bins


def bins_filter_metadata(bgc_table: List[Dict[str, Any]], bins: BinsData) -> Dict[str, List[str]]:
    """Builds the dashboard's bin filter options. If any bin has a quality
    tier, also sets each row's "bin_quality" and adds the quality options.
    """
    metadata = {"bins_list": sorted({row["bin"] for row in bgc_table if row["bin"]})}
    if bins.has_quality():
        for row in bgc_table:
            row["bin_quality"] = (bins.bins[row["bin"]].tier or NO_QUALITY_LABEL) if row["bin"] else UNBINNED_LABEL
        used = {row["bin_quality"] for row in bgc_table}
        metadata["bin_quality_list"] = [label for label in TIERS + (NO_QUALITY_LABEL, UNBINNED_LABEL)
                                        if label in used]
    return metadata


def build_region_bins_lookup(bgc_table: List[Dict[str, Any]], bins: BinsData) -> Dict[str, Dict[str, Any]]:
    """Maps each binned region's anchor to what its region page shows about the bin."""
    lookup = {}
    for row in bgc_table:
        if not row["bin"]:
            continue
        info = bins.bins[row["bin"]]
        lookup[row["anchor_id"]] = {
            "bin": row["bin"],
            "quality": info.tier,
            "completeness": info.completeness,
            "contamination": info.contamination,
            "taxonomy": lowest_rank(info.taxonomy),
        }
    return lookup


def _bin_row(name: str, contigs: Optional[int], rows: List[Dict[str, Any]], info: BinInfo,
             extra_columns: List[str]) -> Dict[str, Any]:
    rows = sorted(rows, key=lambda row: (row["record_index"], row["region_number"]))
    category_counts: Counter = Counter()
    for row in rows:
        category_counts.update(category for category in row["product_categories"].split(", ") if category)
    on_edge = sum(1 for row in rows if row["contig_edge"])
    return {
        "bin": name,
        "contigs": contigs,
        "bgcs": len(rows),
        "complete": len(rows) - on_edge,
        "on_edge": on_edge,
        "known_hits": sum(1 for row in rows if row["most_similar_known"]),
        "categories": [[category, count] for category, count in
                       sorted(category_counts.items(), key=lambda item: (-item[1], item[0]))],
        "anchors": [row["anchor_id"] for row in rows],
        "quality": info.tier,
        "completeness": info.completeness,
        "contamination": info.contamination,
        "taxonomy": info.taxonomy,
        "taxonomy_lowest": lowest_rank(info.taxonomy),
        "taxonomy_ranks": taxonomy_ranks(info.taxonomy),
        # a list in column order, so column names never become JS object keys
        "extra": [info.extra.get(column, "") for column in extra_columns],
    }


def build_bins_page_data(bgc_table: List[Dict[str, Any]], bins: BinsData) -> Dict[str, Any]:
    """Build the data dict for the Genome Bins page.

    Arguments:
        bgc_table: the dashboard's BGC rows, each with a "bin" value
                   (empty for BGCs on unbinned contigs)
        bins: the parsed bins file

    Returns:
        A JSON-serializable dict with summary counts, one row per bin
        (including bins without BGCs), a row for unbinned BGCs, and which
        optional columns have values
    """
    contig_counts = Counter(bins.contigs.values())
    rows_by_bin: Dict[str, List[Dict[str, Any]]] = {name: [] for name in contig_counts}
    unbinned_rows: List[Dict[str, Any]] = []
    for row in bgc_table:
        if row["bin"]:
            rows_by_bin.setdefault(row["bin"], []).append(row)
        else:
            unbinned_rows.append(row)

    infos = list(bins.bins.values())
    extra_columns = [name for name in bins.extra_columns if any(info.extra.get(name) for info in infos)]
    bin_rows = [_bin_row(name, contig_counts.get(name, 0), rows, bins.bins.get(name, BinInfo()), extra_columns)
                for name, rows in rows_by_bin.items()]
    bin_rows.sort(key=lambda bin_row: (-bin_row["bgcs"], bin_row["bin"]))

    summary: Dict[str, Any] = {
        "bins_imported": len(contig_counts),
        "bins_with_bgcs": sum(1 for bin_row in bin_rows if bin_row["bgcs"]),
        "bgcs_in_bins": sum(bin_row["bgcs"] for bin_row in bin_rows),
        "bgcs_unbinned": len(unbinned_rows),
    }
    if bins.has_quality():
        tier_counts = Counter(info.tier or NO_QUALITY_LABEL for info in infos)
        summary["tiers"] = [[label, tier_counts[label]] for label in TIERS + (NO_QUALITY_LABEL,)
                            if tier_counts[label]]
    return {
        "summary": summary,
        "bins": bin_rows,
        "unbinned": _bin_row(UNBINNED_LABEL, None, unbinned_rows, BinInfo(), extra_columns),
        "columns": {
            "quality": bins.has_quality(),
            "completeness": any(info.completeness is not None for info in infos),
            "contamination": any(info.contamination is not None for info in infos),
            "taxonomy": bins.has_taxonomy(),
        },
        "extra_columns": extra_columns,
    }
