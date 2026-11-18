# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

"""Tests for contig-to-bin TSV parsing and per-bin summaries."""

import logging
import os
import tempfile
from unittest import mock

import pytest

from antismash.outputs.html.bins import (
    TIER_HIGH,
    TIER_LOW,
    TIER_MEDIUM,
    UNBINNED_LABEL,
    BinInfo,
    BinsData,
    build_bins_page_data,
    build_region_bins_lookup,
    check_bins_header,
    count_unmatched_contigs,
    get_bin,
    load_bins_mapping,
    lowest_rank,
    parse_bins_file,
    quality_tier,
    taxonomy_ranks,
)


def _write_temp(content: str) -> str:
    """Write content to a temp file and return the path."""
    fd, filepath = tempfile.mkstemp(suffix=".tsv")
    with os.fdopen(fd, "w", encoding="utf-8", newline="") as handle:
        handle.write(content)
    return filepath


def _parse(content: str) -> dict:
    filepath = _write_temp(content)
    try:
        return parse_bins_file(filepath)
    finally:
        os.unlink(filepath)


def _row(bin_name, record_index, region_number, products="NRPS", categories="NRPS",
         contig_edge=False, known=""):
    return {
        "bin": bin_name,
        "anchor_id": f"r{record_index}c{region_number}",
        "record_index": record_index,
        "region_number": region_number,
        "products": products,
        "product_categories": categories,
        "contig_edge": contig_edge,
        "most_similar_known": known,
    }


def test_basic_parsing():
    assert _parse("c1\tbin.1\nc2\tbin.2\n").contigs == {"c1": "bin.1", "c2": "bin.2"}


def test_comments_and_empty_lines_skipped():
    assert _parse("# header\nc1\tbin.1\n\n\nc2\tbin.2\n").contigs == {"c1": "bin.1", "c2": "bin.2"}


def test_malformed_line_skipped(caplog):
    with caplog.at_level(logging.WARNING):
        result = _parse("c1\tbin.1\nc3\nc2\tbin.2\n")
    assert result.contigs == {"c1": "bin.1", "c2": "bin.2"}
    assert "line 2" in caplog.text


def test_crlf_and_trailing_whitespace():
    assert _parse("c1\tbin.1 \r\nc2\t bin.2\t\r\n").contigs == {"c1": "bin.1", "c2": "bin.2"}


def test_duplicate_keeps_first(caplog):
    with caplog.at_level(logging.WARNING):
        result = _parse("c1\tA\nc1\tB\n")
    assert result.contigs == {"c1": "A"}
    assert "1 contig" in caplog.text


def test_get_bin_prefers_record_id():
    mapping = {"new": "A", "old": "B"}
    assert get_bin(mapping, "new", "old") == "A"
    assert get_bin(mapping, "x", "old") == "B"
    assert get_bin(mapping, "x", None) == ""
    assert get_bin(mapping, "x", "") == ""


def test_count_unmatched():
    mapping = {"c1": "A", "c2": "A", "c3": "B"}
    assert count_unmatched_contigs(mapping, ["c1", "zz"]) == 2


def test_page_data_counts():
    mapping = {"c1": "A", "c2": "A", "c3": "B", "c4": "C"}
    rows = [
        _row("A", 1, 1, products="NRPS, T1PKS", categories="NRPS, PKS", contig_edge=True),
        _row("A", 1, 2, products="NRPS", known="x"),
        _row("B", 3, 1, products="terpene", categories="terpene"),
        _row("", 5, 1, products="terpene", categories="terpene"),
    ]
    data = build_bins_page_data(rows, BinsData.from_mapping(mapping))
    assert data["summary"] == {
        "bins_imported": 3,
        "bins_with_bgcs": 2,
        "bgcs_in_bins": 3,
        "bgcs_unbinned": 1,
    }
    first = data["bins"][0]
    assert first["bin"] == "A"
    assert first["contigs"] == 2
    assert first["bgcs"] == 2
    assert first["complete"] == 1
    assert first["on_edge"] == 1
    assert first["known_hits"] == 1
    assert first["categories"] == [["NRPS", 2], ["PKS", 1]]
    assert "types" not in first
    assert data["bins"][-1]["bin"] == "C"
    assert data["bins"][-1]["bgcs"] == 0
    assert data["unbinned"]["bin"] == UNBINNED_LABEL
    assert data["unbinned"]["contigs"] is None
    assert data["unbinned"]["bgcs"] == 1


def test_page_data_anchor_order():
    mapping = {"c1": "A", "c2": "A"}
    rows = [_row("A", 2, 1), _row("A", 1, 3), _row("A", 1, 1)]
    data = build_bins_page_data(rows, BinsData.from_mapping(mapping))
    assert data["bins"][0]["anchors"] == ["r1c1", "r1c3", "r2c1"]


def test_page_data_empty_mapping():
    data = build_bins_page_data([_row("", 1, 1)], BinsData.from_mapping({}))
    assert data["bins"] == []
    assert data["summary"]["bins_imported"] == 0
    assert data["unbinned"]["bgcs"] == 1


def test_page_data_keeps_raw_names():
    name = 'b<1>"x'
    data = build_bins_page_data([_row(name, 1, 1)], BinsData.from_mapping({"c1": name}))
    assert data["bins"][0]["bin"] == name


def test_load_bins_mapping_none_without_path():
    assert load_bins_mapping("", ["c1"]) is None


def test_load_bins_mapping_warns_unmatched(caplog):
    filepath = _write_temp("c1\tA\nmissing\tA\n")
    try:
        with caplog.at_level(logging.WARNING):
            assert load_bins_mapping(filepath, ["c1"]).contigs == {"c1": "A", "missing": "A"}
    finally:
        os.unlink(filepath)
    assert "1 contigs in the bin file were not found in the input" in caplog.text


def test_load_bins_mapping_no_warning_when_all_match(caplog):
    filepath = _write_temp("c1\tA\n")
    try:
        with caplog.at_level(logging.WARNING):
            load_bins_mapping(filepath, ["c1"])
    finally:
        os.unlink(filepath)
    assert "not found" not in caplog.text


def test_headerless_extra_columns_use_first_two(caplog):
    with caplog.at_level(logging.WARNING):
        result = _parse("c1\tbin.1\t0.97\nc2\tbin.2\t1\n")
    assert result.contigs == {"c1": "bin.1", "c2": "bin.2"}
    assert caplog.text.count("extra columns ignored") == 1


def test_count_unmatched_with_normaliser():
    mapping = {"NODE|1": "A", "gone": "B"}
    assert count_unmatched_contigs(mapping, ["NODE1"], normalise=lambda s: s.replace("|", "")) == 1


def test_quality_tier_boundaries():
    assert quality_tier(90.0, 4.99) == TIER_HIGH
    assert quality_tier(90.0, 5.0) == TIER_MEDIUM
    assert quality_tier(89.99, 1.0) == TIER_MEDIUM
    assert quality_tier(50.0, 9.99) == TIER_MEDIUM
    assert quality_tier(50.0, 10.0) == TIER_LOW
    assert quality_tier(49.9, 0.0) == TIER_LOW


def test_quality_tier_missing_values():
    assert quality_tier(None, 1.0) == ""
    assert quality_tier(95.0, None) == ""


def test_taxonomy_ranks_plain_and_gtdb():
    assert taxonomy_ranks("Bacteria; Actinomycetota ;Streptomyces") == ["Bacteria", "Actinomycetota", "Streptomyces"]
    assert taxonomy_ranks("d__Bacteria;p__Actinomycetota;g__Streptomyces;s__") == [
        "Bacteria", "Actinomycetota", "Streptomyces"]
    assert taxonomy_ranks("") == []


def test_lowest_rank_skips_empty_gtdb_ranks():
    assert lowest_rank("d__Bacteria;p__Pseudomonadota;c__;o__;f__;g__;s__") == "Pseudomonadota"
    assert lowest_rank("") == ""


def test_bins_data_from_mapping():
    data = BinsData.from_mapping({"c1": "A", "c2": "A", "c3": "B"})
    assert set(data.bins) == {"A", "B"}
    assert data.bins["A"].tier == ""
    assert not data.has_quality() and not data.has_taxonomy()
    assert data.extra_columns == []


def test_header_two_columns():
    assert _parse("#contig\tbin\nc1\tA\n").contigs == {"c1": "A"}


def test_header_bin_first_and_case_insensitive():
    assert _parse("#Bin\tContig\nA\tc1\n").contigs == {"c1": "A"}


def test_hash_line_without_names_is_comment(caplog):
    with caplog.at_level(logging.WARNING):
        result = _parse("#Contig_ID\tBin_ID\nc1\tA\n")
    assert result.contigs == {"c1": "A"}
    assert "treated as a comment" in caplog.text


def test_half_header_raises():
    with pytest.raises(ValueError, match="'bin'"):
        _parse("#contig\tbin_name\tcompleteness\nc1\tA\t90\n")


def test_only_first_line_can_be_header():
    assert _parse("c1\tA\n#contig\tbin\nc2\tB\n").contigs == {"c1": "A", "c2": "B"}


def test_metadata_columns():
    data = _parse("#contig\tbin\tcompleteness\tcontamination\ttaxonomy\ttaxonomy_16s\n"
                  "c1\tA\t96.2\t1.1\tBacteria;Streptomyces\tStrep\n"
                  "c2\tA\t96.2\t1.1\tBacteria;Streptomyces\tStrep\n"
                  "c3\tB\tNA\t8.3\t\t\n")
    assert data.bins["A"] == BinInfo(96.2, 1.1, "Bacteria;Streptomyces", {"taxonomy_16s": "Strep"})
    assert data.bins["A"].tier == TIER_HIGH
    assert data.bins["B"].completeness is None and data.bins["B"].tier == ""
    assert data.extra_columns == ["taxonomy_16s"]


def test_first_non_empty_value_wins_with_summary_warning(caplog):
    with caplog.at_level(logging.WARNING):
        data = _parse("#contig\tbin\tcompleteness\nc1\tA\t\nc2\tA\t80\nc3\tA\t70\nc4\tA\t60\n")
    assert data.bins["A"].completeness == 80.0
    assert caplog.text.count("completeness") == 1


def test_short_rows_padded_long_rows_skipped(caplog):
    with caplog.at_level(logging.WARNING):
        data = _parse("#contig\tbin\tcompleteness\nc1\tA\nc2\tB\t1\t2\n")
    assert data.contigs == {"c1": "A"}
    assert data.bins["A"].completeness is None
    assert "more fields than the header" in caplog.text


def _check_header(content: str) -> list:
    filepath = _write_temp(content)
    try:
        return check_bins_header(filepath)
    finally:
        os.unlink(filepath)


def test_check_bins_header():
    assert _check_header("c1\tA\n") == []
    assert _check_header("#contig\tbin\n") == []
    assert _check_header("#Contig_ID\tBin_ID\n") == []
    assert "'bin'" in _check_header("\n#contig\tbinname\n")[0]


def test_check_options_reports_half_header():
    from antismash.outputs import html
    filepath = _write_temp("#contig\tbinname\n")
    try:
        assert html.check_options(mock.Mock(html_bins=filepath))
    finally:
        os.unlink(filepath)
    assert html.check_options(mock.Mock(html_bins="")) == []


def test_page_data_metadata_columns():
    bins = BinsData.from_mapping({"c1": "A", "c2": "B"})
    bins.bins["A"] = BinInfo(96.0, 1.0, "d__Bacteria;g__Streptomyces;s__", {"x16s": "S"})
    bins.extra_columns = ["x16s", "empty_col"]
    data = build_bins_page_data([_row("A", 1, 1)], bins)
    a = next(b for b in data["bins"] if b["bin"] == "A")
    assert a["quality"] == TIER_HIGH
    assert a["taxonomy_lowest"] == "Streptomyces"
    assert a["taxonomy_ranks"] == ["Bacteria", "Streptomyces"]
    assert a["extra"] == {"x16s": "S"}
    assert data["columns"] == {"quality": True, "completeness": True, "contamination": True, "taxonomy": True}
    assert data["extra_columns"] == ["x16s"]
    assert data["summary"]["tiers"] == [[TIER_HIGH, 1], ["No quality info", 1]]
    assert data["unbinned"]["quality"] == "" and data["unbinned"]["extra"] == {}


def test_page_data_two_column_file_unchanged():
    data = build_bins_page_data([_row("A", 1, 1)], BinsData.from_mapping({"c1": "A"}))
    assert data["columns"] == {"quality": False, "completeness": False, "contamination": False, "taxonomy": False}
    assert data["extra_columns"] == []
    assert "tiers" not in data["summary"]


def test_region_bins_lookup():
    bins = BinsData.from_mapping({"c1": "A"})
    bins.bins["A"] = BinInfo(96.24, 1.1, "d__Bacteria;g__Streptomyces;s__")
    rows = [_row("A", 1, 1), _row("", 2, 1)]
    assert build_region_bins_lookup(rows, bins) == {
        "r1c1": {"bin": "A", "quality": TIER_HIGH, "completeness": 96.24,
                 "contamination": 1.1, "taxonomy": "Streptomyces"}}


def test_nan_and_inf_are_not_numbers():
    data = _parse("#contig\tbin\tcompleteness\tcontamination\nc1\tA\tnan\t1\nc2\tB\t95\tinf\n")
    assert data.bins["A"].completeness is None and data.bins["A"].tier == ""
    assert data.bins["B"].contamination is None and data.bins["B"].tier == ""


def test_utf8_bom_before_header():
    content = "﻿#contig\tbin\tcompleteness\tcontamination\nc1\tA\t95\t1\n"
    assert _parse(content).bins["A"].tier == TIER_HIGH
    assert _check_header("﻿#contig\tbinname\n")
