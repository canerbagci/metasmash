# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Responsible for creating the single web page results """

import abc as abstract
<<<<<<< HEAD
import base64
=======
from collections import defaultdict
>>>>>>> upstream/master
import dataclasses
import gzip
import importlib
import pkgutil
import string
import os
<<<<<<< HEAD
from typing import cast, Any, Callable, ClassVar, Dict, IO, List, Tuple, Optional
=======
from typing import cast, Any, Callable, ClassVar, Dict, List, Self, Tuple, Optional
>>>>>>> upstream/master

from antismash.common import json, path
from antismash.common.html_renderer import (
    FileTemplate,
    HTMLSections,
    Markup,
    docs_link,
    get_antismash_js_version,
    get_antismash_js_url,
)
from antismash.common.layers import RecordLayer, RegionLayer, OptionsLayer
from antismash.common.module_results import ModuleResults
from antismash.common.secmet import Record
from antismash.config import ConfigType
from antismash.modules import tfbs_finder as tfbs, tta
from antismash.outputs import gbk as gbk_output
from antismash.outputs.html import js
from antismash.outputs.html.bins import BinsData, build_bins_page_data, build_region_bins_lookup
from antismash.custom_typing import AntismashModule, VisualisationModule

from .visualisers import gene_table
from .streaming_summary import StreamingRecordSummary

TEMPLATE_PATH = path.get_full_path(__file__, "templates")

_BUTTON_CLASS = "button-like legend-selector"
_SYMBOL_CLASS = "legend-symbol"
_STATIC_CLASS = "legend-selector-static"


class FilterData:
    """ Configuration for interactive region filtering """
    def __init__(self, *, types_present: dict[str, list[str]],
                 clear_marker: Markup | None = None,
                 selectors: dict[str, str] | None = None,
                 ) -> None:
        if selectors is None:
            selectors = {
                "singleFilterRemoveButton": ".clear-marker",
            }
        if clear_marker is None:
            clear_marker = Markup(
                '<svg class="clear-marker" xmlns="http://www.w3.org/2000/svg" viewBox="2 2 12 12">'
                '<g stroke="currentColor"><path d="M12 12 4 4M12 4l-8 8" stroke-width="2">'
                '</path></g></svg>'
            )
        self.types_present = types_present
        self.selectors = selectors
        self.clear_marker = clear_marker

    @classmethod
    def from_records(cls, records: list[Record],
                     *, clear_marker: Markup = None, selectors: dict[str, str] = None,
                     ) -> Self:
        """ Build filtering data from records """
        category_to_products = defaultdict(set)
        for rec in records:
            for region in rec.get_regions():
                for cluster in region.get_unique_protoclusters():
                    category_to_products[cluster.product_category].add(cluster.product)
        types_present = {key: sorted(val, key=lambda x: x.lower())
                         for key, val in category_to_products.items()}

        return cls(
            types_present=types_present,
            clear_marker=clear_marker,
            selectors=selectors,
        )

    def to_javascript_config(self) -> dict[str, Any]:
        """ Builds the config subset for the javascript interactions """
        return {
            "selectors": self.selectors,
            "clearMarkerContent": str(self.clear_marker),
        }


@dataclasses.dataclass(kw_only=True)
class LegendBase(abstract.ABC):
    """ A base class for region viewer legends.
    """
    @abstract.abstractmethod
    def build_html(self) -> Markup:
        """ The HTML to use for this specific legend """

# pylint: disable=unused-argument
    def is_relevant(self, results: dict[str, ModuleResults], region: RegionLayer,
                    record: Record, options: ConfigType,
                    ) -> bool:
        """ Determines if the legend is relevant for the given result set(s).

            Arguments:
                results: a mapping of module name to results for each module
                region: the region in question
                record: the record the region belongs to
                options: the general run options

            Returns:
                a boolean indicating if the legend is relevant
        """
        return True
# pylint: enable=unused-argument


@dataclasses.dataclass(kw_only=True)
class LegendSpacer(LegendBase):
    """ An empty legend object for use as a spacer """
    def build_html(self) -> Markup:
        return Markup('<div style="margin-right: 2em"></div>')


@dataclasses.dataclass(kw_only=True)
class Legend(LegendBase):
    """ A full legend item, specifying any HTML, CSS, and relevance.

        Arguments:
            css_class: the CSS class(es) to add to the legend element created
            label: the text shown to the user in the legend element
            include_css_in_inner: whether the CSS should also apply to child elements
            relevant_when: an optional override function to use for determining relevance
    """
    css_class: str
    label: str
    include_css_in_inner: bool = True
    relevant_when: None | Callable[[dict[str, ModuleResults], RegionLayer, Record, ConfigType],
                                   bool] = None
    OUTER_CLASS: ClassVar[str] = _BUTTON_CLASS
    INNER_CLASS: ClassVar[str] = "legend-field"

    def is_relevant(self, results: dict[str, ModuleResults], region: RegionLayer, record: Record,
                    options: ConfigType) -> bool:
        if self.relevant_when is None:
            return super().is_relevant(results, region, record, options)
        return self.relevant_when(results, region, record, options)

    def _build_core(self) -> Markup:
        return Markup("")

    def build_html(self) -> Markup:
        return Markup(
            f'<div class="{self.OUTER_CLASS}" data-id="{self.css_class}">'
            f' <div class="{self.INNER_CLASS} {self.css_class if self.include_css_in_inner else ""}">'
            f'  {self._build_core()}</div>'
            f' <div class="legend-label">{self.label}</div>'
            "</div>"
        )


@dataclasses.dataclass(kw_only=True)
class SymbolLegend(Legend):
    """ A legend variant that can display a symbol in the label

        Arguments:
            symbol: the markup to use for the symbol itself
    """
    INNER_CLASS: ClassVar[str] = _SYMBOL_CLASS
    symbol: Markup
    include_css_in_inner: bool = False

    def _build_core(self) -> Markup:
        return self.symbol


@dataclasses.dataclass(kw_only=True)
class StaticLegend(Legend):
    """ A legend variant that cannot be interacted with """
    OUTER_CLASS: ClassVar[str] = "legend-selector-static"


@dataclasses.dataclass(kw_only=True)
class StaticSymbolLegend(SymbolLegend, StaticLegend):
    """ A legend variant that contains a symbol and cannot be interacted with """


LEGENDS = [
    Legend(css_class="legend-type-biosynthetic", label="core biosynthetic genes"),
    Legend(css_class="legend-type-biosynthetic-additional", label="additional biosynthetic genes"),
    Legend(css_class="legend-type-transport", label="transport related genes"),
    Legend(css_class="legend-type-regulatory", label="regulatory genes"),
    LegendSpacer(),
    SymbolLegend(css_class="legend-resistance", label="resistance", symbol=Markup(
        '<svg viewbox="0 0 8 8">'
        ' <rect x=0 y=2 height=4 width=8 class="svgene-resistance"></rect>'
        '</svg>'
    )),
    SymbolLegend(css_class="legend-tta-codon", label="TTA codons", symbol=Markup(
            '<svg viewbox="0 0 6 6">'
            ' <polyline class="svgene-tta-codon" points="3,0 0,6 6,6 3,0">'
            '</svg>'
        ), relevant_when=(
            lambda results, _region, record, options:
                tta.__name__ in results and record.get_gc_content() >= options.tta_threshold
        ),
    ),
    SymbolLegend(css_class="legend-binding-site", label="binding site", symbol=Markup(
            '<svg viewbox="0 -1 8 8">'
            ' <g class="svgene-binding-site">'
            '  <line x1="4" y1="8" x2="4" y1="4"></line>'
            '  <circle cx="4" cy="2" r="2"></circle>'
            ' </g>'
            '</svg>'
        ), relevant_when=lambda results, _region, _record, _options: tfbs.__name__ in results,
    ),
    StaticLegend(css_class="legend-border-cassis", label="cluster extent as predicted by CASSIS",
                 relevant_when=lambda _results, region, _record, _options: region.has_subregion_by_tool("cassis"),
                 ),
]


def _strip_leading_whitespace(text: str) -> str:
    """Strip leading spaces from each line — faster than regex for large strings."""
    return "\n".join(line.lstrip(" ") for line in text.split("\n"))


def _get_visualisers() -> List[VisualisationModule]:
    """ Gather all the visualisation-only submodules """
    modules = []
    for module_data in pkgutil.walk_packages([path.get_full_path(__file__, "visualisers")]):
        module = importlib.import_module(f"antismash.outputs.html.visualisers.{module_data.name}")
        assert hasattr(module, "has_enough_results"), f"bad visualisation module: {module_data.name}"
        modules.append(cast(VisualisationModule, module))
    return modules


VISUALISERS = _get_visualisers()


def build_json_data(records: List[Record], results: List[Dict[str, ModuleResults]],
                    options: ConfigType, all_modules: List[AntismashModule]) -> Tuple[
                        List[Dict[str, Any]],
                        dict[str, dict[str, json.JSONCompatible]],
                    ]:
    """ Builds JSON versions of records and domains for use in drawing SVGs with
        javascript.

        Arguments:
            records: a list of Records to convert
            results: a dictionary mapping record id to a list of ModuleResults to convert
            options: antiSMASH options

        Returns:
            a tuple of
                a list of JSON-friendly dicts representing records
                a list of JSON-friendly dicts representing domains
    """

    js_records = js.convert_records(records, results, options)

    js_results: dict[str, dict[str, json.JSONCompatible]] = {}

    for i, record in enumerate(records):
        json_record = js_records[i]
        json_record['seq_id'] = "".join(char for char in json_record['seq_id'] if char in string.printable)
        for region, json_region in zip(record.get_regions(), json_record['regions']):
            handlers = find_plugins_for_cluster(all_modules, json_region)
            region_results = {}
            for handler in handlers:
                # if there's no results for the module, don't let it try
                if handler.__name__ not in results[i]:
                    continue
                if hasattr(handler, "generate_javascript_data"):
                    data = handler.generate_javascript_data(record, region, results[i][handler.__name__])
                    region_results[handler.__name__] = data

            for aggregator in VISUALISERS:
                if not hasattr(aggregator, "generate_javascript_data"):
                    continue
                if aggregator.has_enough_results(record, region, results[i]):
                    data = aggregator.generate_javascript_data(record, region, results[i])
                    region_results[aggregator.__name__] = data

            if region_results:
                js_results[RegionLayer.build_anchor_id(region)] = region_results

    return js_records, js_results


_LIGHTWEIGHT_REGION_KEYS = {"anchor", "start", "end", "idx", "type", "products",
                            "product_categories", "cssClass"}


def _make_lightweight_region(region: Dict[str, Any]) -> Dict[str, Any]:
    """ Returns a copy of a region dict containing only the keys needed for
        the index page (no orfs, clusters, sites, or sources).
    """
    return {k: v for k, v in region.items() if k in _LIGHTWEIGHT_REGION_KEYS}


def _build_regions_index(records: List[Dict[str, Any]],
                         ) -> Tuple[List[Dict[str, Any]], Dict[str, Any], Dict[str, Dict[str, Any]]]:
    """ Builds lightweight record copies, the regions index, and collects
        per-region full JSON data.

        Returns:
            a tuple of
                lightweight records (for the index file),
                regions_index dict,
                per-region full JSON keyed by anchor
    """
    lightweight_records = []
    regions_index: Dict[str, Any] = {"order": []}
    per_region_json: Dict[str, Dict[str, Any]] = {}

    for record in records:
        if not record["regions"]:
            continue  # skip records with no regions to reduce regions.js size
        light_record = {k: v for k, v in record.items() if k != "regions"}
        light_record["regions"] = []
        for region in record["regions"]:
            anchor = region["anchor"]
            light_region = _make_lightweight_region(region)
            light_record["regions"].append(light_region)
            regions_index[anchor] = light_region
            regions_index["order"].append(anchor)
            per_region_json[anchor] = region
        lightweight_records.append(light_record)

    return lightweight_records, regions_index, per_region_json


def _write_regions_index(lightweight_records: List[Dict[str, Any]],
                         regions_index: Dict[str, Any],
                         output_dir: str) -> None:
    """ Writes the lightweight regions.js index file. """
    with open(os.path.join(output_dir, "regions.js"), "w", encoding="utf-8") as handle:
        handle.write(f"var recordData = {json.dumps(lightweight_records)};\n")
        handle.write(f"var all_regions = {json.dumps(regions_index)};\n")
        handle.write("var resultsData = {};\n")
        handle.write("var regionHTML = {};\n")
        handle.write("var lazyLoading = true;\n")


def encode_region_payload(region_json: Dict[str, Any],
                          results: dict[str, json.JSONCompatible],
                          html: str) -> str:
    """ gzip + base64 encode one region's (json, results, html) for the regions_data bundles. """
    payload = json.dumps({"region": region_json, "results": results, "html": html})
    compressed = gzip.compress(payload.encode("utf-8"), compresslevel=6)
    return base64.b64encode(compressed).decode("ascii")


REGIONS_DATA_DIR = "regions_data"
REGIONS_DATA_BUNDLE_BYTES = 5 * 1024 * 1024


class StreamingRegionDataWriter:
    """ Writes all per-region data into a directory of compressed JS bundles.

        Each region's data (region JSON, module results, rendered HTML) is
        individually gzip-compressed and base64-encoded, then appended to the
        current bundle file (regions_data/0001.js, ...); a new bundle is started
        once the current one reaches max_bytes. regions_data/index.js maps each
        region to its bundle
    """
    def __init__(self, output_dir: str, max_bytes: int = REGIONS_DATA_BUNDLE_BYTES) -> None:
        self._dir = os.path.join(output_dir, REGIONS_DATA_DIR)
        os.makedirs(self._dir, exist_ok=True)
        self._max_bytes = max_bytes
        self._handle: Optional[IO[str]] = None
        self._bundle = 0
        self._bundle_size = 0
        self._index: Dict[str, int] = {}

    def _start_bundle(self) -> None:
        if self._handle is not None:
            self._handle.close()
        self._bundle += 1
        path = os.path.join(self._dir, f"{self._bundle:04d}.js")
        self._handle = open(path, "w", encoding="utf-8")  # pylint: disable=consider-using-with
        self._handle.write("var _regionsData = _regionsData || {};\n")
        self._bundle_size = 0

    def write_region(self, anchor: str, region_json: Dict[str, Any],
                     results: dict[str, json.JSONCompatible],
                     html: str) -> None:
        """ Encode and write a single region's data to the current bundle. """
        self.write_region_encoded(anchor, encode_region_payload(region_json, results, html))

    def write_region_encoded(self, anchor: str, encoded: str) -> None:
        """ Append an already gzip+base64-encoded region payload (from encode_region_payload). """
        if self._handle is None or self._bundle_size >= self._max_bytes:
            self._start_bundle()
        assert self._handle is not None
        line = f"_regionsData[{json.dumps(anchor)}] = \"{encoded}\";\n"
        self._handle.write(line)
        self._bundle_size += len(line)
        self._index[anchor] = self._bundle

    def finalize(self) -> None:
        """ Close the last bundle and write the region -> bundle index. """
        if self._handle is not None:
            self._handle.close()
            self._handle = None
        with open(os.path.join(self._dir, "index.js"), "w", encoding="utf-8") as handle:
            handle.write(f"var _regionsDataIndex = {json.dumps(self._index)};\n")


def _write_compressed_data_file(output_dir: str,
                                per_region_json: Dict[str, Dict[str, Any]],
                                module_results: dict[str, dict[str, json.JSONCompatible]],
                                region_html: Dict[str, str]) -> None:
    """ Writes the compressed regions_data bundles for all regions (classic path). """
    writer = StreamingRegionDataWriter(output_dir)
    for anchor, region_json in per_region_json.items():
        results = module_results.get(anchor, {})
        html = region_html.get(anchor, "")
        writer.write_region(anchor, region_json, results, html)
    writer.finalize()


def _write_region_page(options_layer: OptionsLayer, page_title: str, as_js_url: str,
                       output_dir: str) -> None:
    """ Writes region.html, the lightweight single-region page the dashboard links to. """
    template = FileTemplate(os.path.join(TEMPLATE_PATH, "region_page.html"))
    content = template.render(options=options_layer, page_title=page_title, as_js_url=as_js_url)
    with open(os.path.join(output_dir, "region.html"), "w", encoding="utf-8") as handle:
        handle.write(_strip_leading_whitespace(content))


def _script_json(data: Any) -> Any:
    """ Serialises data as JSON that is safe to embed inside an inline <script> block,
        escaping "<" so that user-supplied strings (e.g. bin names) can't close the tag.
    """
    from markupsafe import Markup
    return Markup(json.dumps(data).replace("<", "\\u003c"))


def _write_bins_page(options_layer: OptionsLayer, page_title: str, bgc_table: List[Dict[str, Any]],
                     bins: BinsData, output_dir: str) -> None:
    """ Writes bins.html, the Genome Bins summary page, and the bin lookup
        that region pages use for their bin line.
    """
    os.makedirs(os.path.join(output_dir, REGIONS_DATA_DIR), exist_ok=True)
    with open(os.path.join(output_dir, REGIONS_DATA_DIR, "bins.js"), "w", encoding="utf-8") as handle:
        handle.write(f"var regionBins = {_script_json(build_region_bins_lookup(bgc_table, bins))};\n")
    bins_data = build_bins_page_data(bgc_table, bins)
    template = FileTemplate(os.path.join(TEMPLATE_PATH, "bins.html"))
    content = template.render(options=options_layer, page_title=page_title, data=bins_data,
                              bins_json=_script_json(bins_data))
    with open(os.path.join(output_dir, "bins.html"), "w", encoding="utf-8") as handle:
        handle.write(_strip_leading_whitespace(content))


def _render_all_region_html(record_layers: List[RecordLayer],
                            per_region_json: Dict[str, Dict[str, Any]],
                            results_by_record_id: Dict[str, Dict[str, ModuleResults]],
                            html_sections: Dict[str, Dict[int, List[HTMLSections]]],
                            options_layer: OptionsLayer,
                            svg_tooltip: str) -> Dict[str, str]:
    """ Renders HTML fragments for all regions.

        Returns:
            a dict mapping anchor to rendered HTML string
    """
    fragment_template = FileTemplate(os.path.join(TEMPLATE_PATH, "region_fragment.html"))
    region_html: Dict[str, str] = {}

    for record_layer in record_layers:
        for region_layer in record_layer.regions:
            anchor = region_layer.anchor_id
            if anchor not in per_region_json:
                continue
            content = fragment_template.render(
                record=record_layer, region=region_layer, options=options_layer,
                results_by_record_id=results_by_record_id,
                sections=html_sections,
                svg_tooltip=svg_tooltip,
                legends=LEGENDS,
            )
            region_html[anchor] = content

    return region_html


def _write_all_region_data(record_layers: List[RecordLayer],
                            per_region_json: Dict[str, Dict[str, Any]],
                            module_results: dict[str, dict[str, json.JSONCompatible]],
                            results_by_record_id: Dict[str, Dict[str, ModuleResults]],
                            html_sections: Dict[str, Dict[int, List[HTMLSections]]],
                            options: ConfigType,
                            options_layer: OptionsLayer,
                            svg_tooltip: str) -> None:
    """ Renders all region HTML and writes the compressed regions_data bundles. """
    region_html = _render_all_region_html(
        record_layers, per_region_json, results_by_record_id,
        html_sections, options_layer, svg_tooltip,
    )
    _write_compressed_data_file(options.output_dir, per_region_json, module_results, region_html)


def write_regions_js(records: List[Dict[str, Any]], output_dir: str,
<<<<<<< HEAD
                     module_results: dict[str, dict[str, json.JSONCompatible]]) -> None:
    """ Writes a lightweight regions.js index plus compressed regions_data bundles.

        NOTE: This is the legacy entry point used by the classic (non-streaming)
        path when called without HTML fragment data. Per-region data written here
        will NOT include regionHTML; use generate_webpage() for the full flow.
    """
    lightweight_records, regions_index, per_region_json = _build_regions_index(records)
    _write_regions_index(lightweight_records, regions_index, output_dir)

    _write_compressed_data_file(output_dir, per_region_json, module_results, {})
=======
                     module_results: dict[str, dict[str, json.JSONCompatible]],
                     *,
                     as_js_config: dict[str, Any] = None,
                     ) -> None:
    """ Writes out the cluster and domain JSONs to file for the javascript sections
        of code.

        Arguments:
            records: the JSON representation of record data to pass along
            output_dir: the path to the output directory in which to write the file
            module_results: the JSON representations of module results,
                keyed by region identifier, then module name
            as_js_config: config options to pass through to relevant javascript modules, if any
    """
    if as_js_config is None:
        as_js_config = {}

    with open(os.path.join(output_dir, "regions.js"), "w", encoding="utf-8") as handle:
        handle.write(f"var recordData = {json.dumps(records)};\n")
        regions: Dict[str, Any] = {"order": []}
        for record in records:
            for region in record['regions']:
                regions[region['anchor']] = region
                regions['order'].append(region['anchor'])
        handle.write(f"var all_regions = {json.dumps(regions)};\n")
        handle.write(f"var resultsData = {json.dumps(module_results)};\n")
        handle.write(f"var config = {json.dumps(as_js_config)};\n")
>>>>>>> upstream/master


def generate_html_sections(records: List[RecordLayer], results: Dict[str, Dict[str, ModuleResults]],
                           options: ConfigType) -> Dict[str, Dict[int, List[HTMLSections]]]:
    """ Generates a mapping of record->region->HTMLSections for each record, region and module

        Arguments:
            records: a list of RecordLayers to pass through to the modules
            results: a dictionary mapping record name to
                        a dictionary mapping each module name to its results object
            options: the current antiSMASH config

        Returns:
            a dictionary mapping record id to
                a dictionary mapping region number to
                    a list of HTMLSections, one for each module
    """
    details = {}
    for record in records:
        record_details = {}
        record_result = results[record.id]
        for region in record.regions:
            sections = []
            for handler in region.handlers:
                if handler.will_handle(region.products, region.product_categories):
                    handler_results = record_result.get(handler.__name__)
                    if handler_results is None:
                        continue
                    sections.append(handler.generate_html(region, handler_results, record, options))
            for aggregator in VISUALISERS:
                if not hasattr(aggregator, "generate_html"):
                    continue
                if aggregator.has_enough_results(record.seq_record, region.region_feature, record_result):
                    section = aggregator.generate_html(region, record_result, record, options)
                    # as a special case, the first section of a region should always be the gene table
                    if aggregator is gene_table:
                        sections.insert(0, section)
                    else:
                        sections.append(section)
            record_details[region.get_region_number()] = sections
        details[record.id] = record_details
    return details


def find_local_antismash_js_path(options: ConfigType) -> Optional[str]:
    """ Finds the a path to a local copy of antismash.js, if possible,
        otherwise returns None.
    """
    # is a copy in the js directory?
    js_path = path.locate_file(path.get_full_path(__file__, "js", "antismash.js"), silent=True)
    if js_path:
        return js_path

    # is it in the databases?
    version = get_antismash_js_version()
    js_path = path.locate_file(os.path.join(options.database_dir, "as-js", version, "antismash.js"), silent=True)
    if js_path:
        return js_path

    # then it doesn't exist
    return None


def build_antismash_js_url(options: ConfigType) -> str:
    """ Build the URL to the javascript that will be embedded in the HTML.
        If a local version is available, it will be copied into the output directory,
        otherwise a full remote URL will be used.

        Arguments:
            options: the antiSMASH config

        Returns:
            a string of the URL, whether relative or absolute
    """
    if find_local_antismash_js_path(options):
        return "js/antismash.js"  # generic local path after copy
    return get_antismash_js_url()


def _build_record_layers(records: List[Record], results: List[Dict[str, ModuleResults]],
                         options_layer: OptionsLayer,
                         ) -> Tuple[List[RecordLayer], List[RecordLayer], Dict[str, Dict[str, ModuleResults]]]:
    """ Constructs RecordLayer objects, split by whether they have regions.

<<<<<<< HEAD
        Returns:
            a tuple of
                record layers with regions,
                record layers without regions,
                results keyed by record id
    """
=======
    if legends is None:
        legends = LEGENDS
    json_records, js_results = build_json_data(records, results, options, all_modules)
    filter_data = FilterData.from_records(records)
    as_js_config = {
        "filters": filter_data.to_javascript_config(),
    }
    write_regions_js(json_records, options.output_dir, js_results, as_js_config=as_js_config)

    template = FileTemplate(os.path.join(TEMPLATE_PATH, "overview.html"))

    options_layer = OptionsLayer(options, all_modules)
>>>>>>> upstream/master
    record_layers_with_regions = []
    record_layers_without_regions = []
    results_by_record_id: Dict[str, Dict[str, ModuleResults]] = {}
    for record, record_results in zip(records, results):
        if record.get_regions():
            record_layers_with_regions.append(RecordLayer(record, None, options_layer))
        else:
            record_layers_without_regions.append(RecordLayer(record, None, options_layer))
        results_by_record_id[record.id] = record_results
    return record_layers_with_regions, record_layers_without_regions, results_by_record_id


_CACHED_FRAGMENT_TEMPLATE: Optional[FileTemplate] = None
_CACHED_SVG_TOOLTIP: Optional[str] = None


def _get_fragment_template() -> FileTemplate:
    """Return a cached FileTemplate for region_fragment.html."""
    global _CACHED_FRAGMENT_TEMPLATE
    if _CACHED_FRAGMENT_TEMPLATE is None:
        _CACHED_FRAGMENT_TEMPLATE = FileTemplate(os.path.join(TEMPLATE_PATH, "region_fragment.html"))
    return _CACHED_FRAGMENT_TEMPLATE


def _get_svg_tooltip() -> str:
    """Return a cached SVG tooltip string."""
    global _CACHED_SVG_TOOLTIP
    if _CACHED_SVG_TOOLTIP is None:
        _CACHED_SVG_TOOLTIP = _build_svg_tooltip()
    return _CACHED_SVG_TOOLTIP


def _build_svg_tooltip() -> str:
    """ Builds the standard SVG tooltip text used across region rendering. """
    svg_tooltip = ("Shows the layout of the region, marking coding sequences and areas of interest. "
                   "Clicking a gene will select it and show any relevant details. "
                   "Clicking an area feature (e.g. a candidate cluster) will select all coding "
                   "sequences within that area. Double clicking an area feature will zoom to that area. "
                   "Multiple genes and area features can be selected by clicking them while holding the Ctrl key."
                   )
    doc_target = "understanding_output/#the-antismash-5-region-concept"
    svg_tooltip += f"<br>More detailed help is available {docs_link('here', doc_target)}."
    return svg_tooltip


def _build_json_data_for_record(record: Record, record_results: Dict[str, ModuleResults],
                                 options: ConfigType, all_modules: List[AntismashModule],
                                 ) -> Tuple[Dict[str, Any], dict[str, dict[str, json.JSONCompatible]]]:
    """ Single-record version of build_json_data.

        Returns:
            a tuple of
                the JSON-friendly record dict,
                module JS results keyed by region anchor
    """
    json_record = js.convert_record(record, options, record_results)
    json_record['seq_id'] = "".join(
        char for char in json_record['seq_id'] if char in string.printable
    )

    js_results: dict[str, dict[str, json.JSONCompatible]] = {}
    for region, json_region in zip(record.get_regions(), json_record['regions']):
        handlers = find_plugins_for_cluster(all_modules, json_region)
        region_results = {}
        for handler in handlers:
            if handler.__name__ not in record_results:
                continue
            if hasattr(handler, "generate_javascript_data"):
                data = handler.generate_javascript_data(record, region, record_results[handler.__name__])
                region_results[handler.__name__] = data

        for aggregator in VISUALISERS:
            if not hasattr(aggregator, "generate_javascript_data"):
                continue
            if aggregator.has_enough_results(record, region, record_results):
                data = aggregator.generate_javascript_data(record, region, record_results)
                region_results[aggregator.__name__] = data

        if region_results:
            js_results[RegionLayer.build_anchor_id(region)] = region_results

    return json_record, js_results


def _generate_html_sections_for_record(record_layer: RecordLayer,
                                        record_results: Dict[str, ModuleResults],
                                        options: ConfigType,
                                        ) -> Dict[int, List[HTMLSections]]:
    """ Single-record version of generate_html_sections.

        Returns:
            a dict mapping region number to a list of HTMLSections
    """
    record_details: Dict[int, List[HTMLSections]] = {}
    for region in record_layer.regions:
        sections = []
        for handler in region.handlers:
            if handler.will_handle(region.products, region.product_categories):
                handler_results = record_results.get(handler.__name__)
                if handler_results is None:
                    continue
                sections.append(handler.generate_html(region, handler_results, record_layer, options))
        for aggregator in VISUALISERS:
            if not hasattr(aggregator, "generate_html"):
                continue
            if aggregator.has_enough_results(record_layer.seq_record, region.region_feature, record_results):
                section = aggregator.generate_html(region, record_results, record_layer, options)
                if aggregator is gene_table:
                    sections.insert(0, section)
                else:
                    sections.append(section)
        record_details[region.get_region_number()] = sections
    return record_details


def generate_region_files_for_record(record: Record, record_results: Dict[str, ModuleResults],
                                      options: ConfigType, all_modules: List[AntismashModule],
                                      options_layer: OptionsLayer,
                                      data_writer: Optional[StreamingRegionDataWriter] = None,
                                      ) -> Tuple[Dict[str, Any], Optional[StreamingRecordSummary]]:
    """ Streaming entry point: process a single record and write its per-region
        data immediately. Returns lightweight record metadata for the index
        and the RecordLayer (or None if no regions).

        When data_writer is provided, region data is appended to the
        compressed regions_data bundles.

        This function is called incrementally as each record completes analysis,
        keeping memory bounded by writing and discarding per-region JSON data
        before the next record is processed.

        Returns:
            a tuple of
                lightweight JSON record dict (for the regions.js index),
                StreamingRecordSummary if the record has regions (else None)
    """
    light_record, summary, region_payloads = render_region_files_for_record(
        record, record_results, options, all_modules, options_layer)
    if data_writer is not None:
        for anchor, encoded in region_payloads:
            data_writer.write_region_encoded(anchor, encoded)
    return light_record, summary


def render_region_files_for_record(record: Record, record_results: Dict[str, ModuleResults],
                                   options: ConfigType, all_modules: List[AntismashModule],
                                   options_layer: OptionsLayer,
                                   ) -> Tuple[Dict[str, Any], Optional["StreamingRecordSummary"],
                                              List[Tuple[str, str]]]:
    """ The heavy per-record region rendering.

        Builds the JSON + HTML for each region and encodes it, but does not touch the
        shared regions_data bundles (data_writer).

        Returns:
            (light_record, StreamingRecordSummary or None,
             [(anchor, encoded region payload), ...])
    """
    # Build JSON data for this record
    json_record, js_results = _build_json_data_for_record(record, record_results, options, all_modules)

    # Build lightweight record for the index
    light_record = {k: v for k, v in json_record.items() if k != "regions"}
    light_record["regions"] = [_make_lightweight_region(r) for r in json_record["regions"]]

    if not record.get_regions():
        return light_record, None, []

    # Build record layer and HTML sections
    record_layer = RecordLayer(record, None, options_layer)
    results_by_record_id = {record.id: record_results}
    html_sections = {record.id: _generate_html_sections_for_record(record_layer, record_results, options)}

    svg_tooltip = _get_svg_tooltip()
    fragment_template = _get_fragment_template()

    region_payloads: List[Tuple[str, str]] = []
    for region_layer, json_region in zip(record_layer.regions, json_record["regions"]):
        anchor = region_layer.anchor_id
        content = fragment_template.render(
            record=record_layer, region=region_layer, options=options_layer,
            results_by_record_id=results_by_record_id,
            sections=html_sections,
            svg_tooltip=svg_tooltip,
            legends=LEGENDS,
        )
        # encode here (in the worker) so the parent only does the cheap append
        region_payloads.append((anchor, encode_region_payload(json_region, js_results.get(anchor, {}), content)))

    return light_record, StreamingRecordSummary.from_record_layer(record_layer), region_payloads


def generate_streaming_dashboard(record_summaries: List[StreamingRecordSummary],
                                 options_layer: OptionsLayer, page_title: str,
                                 taxonomy_mapping: Optional[Dict[str, str]] = None,
                                 skipped_record_count: int = 0,
                                 bins_mapping: Optional[BinsData] = None,
                                 ) -> Tuple[str, Dict[str, Any]]:
    """Generates the dashboard HTML page from lightweight streaming summaries.

        Returns:
            a tuple of the page content and the dashboard data it was built from
    """
    from antismash.outputs.html.dashboard import build_dashboard_data_from_summaries

    template = FileTemplate(os.path.join(TEMPLATE_PATH, "dashboard.html"))
    data = build_dashboard_data_from_summaries(
        record_summaries,
        taxonomy_mapping=taxonomy_mapping or {},
        skipped_record_count=skipped_record_count,
        bins_mapping=bins_mapping,
    )
    has_taxonomy = bool(taxonomy_mapping)

    content = template.render(
        options=options_layer,
        page_title=page_title,
        data=data,
        dashboard_json=_script_json(data),
        has_taxonomy=has_taxonomy,
        has_bins=data["has_bins"],
        has_bin_quality=data["has_bin_quality"],
    )
    return content, data


def finalize_streaming_html_output(lightweight_records: List[Dict[str, Any]],
                                   record_summaries: List[StreamingRecordSummary],
                                   options: ConfigType, all_modules: List[AntismashModule],
                                   taxonomy_mapping: Optional[Dict[str, str]] = None,
                                   skipped_record_count: int = 0,
                                   bins_mapping: Optional[BinsData] = None,
                                   ) -> None:
    """Streaming finalization that uses lightweight record summaries only."""
    import logging  # local import: timing instrumentation for the finalize tail
    import time as _time
    _t0 = _time.monotonic()
    options_layer = OptionsLayer(options, all_modules)

    record_order = {"".join(char for char in summary.id if char in string.printable): summary.record_index
                    for summary in record_summaries}
    lightweight_records = sorted(lightweight_records,
                                 key=lambda light: record_order.get(light["seq_id"], float("inf")))

    regions_index: Dict[str, Any] = {"order": []}
    for light_record in lightweight_records:
        for light_region in light_record["regions"]:
            anchor = light_region["anchor"]
            regions_index[anchor] = light_region
            regions_index["order"].append(anchor)

    _write_regions_index(lightweight_records, regions_index, options.output_dir)
    _t_index = _time.monotonic()

    sorted_records = sorted(record_summaries, key=lambda record: record.record_index)

    regions_written = sum(len(record.regions) for record in sorted_records)
    job_id = os.path.basename(options.output_dir)
    page_title = options.output_basename
    if options.html_title:
        page_title = options.html_title

    svg_tooltip = _build_svg_tooltip()
    as_js_url = build_antismash_js_url(options)

    template = FileTemplate(os.path.join(TEMPLATE_PATH, "overview.html"))
    regions_content = template.render(
        records=sorted_records, options=options_layer,
        version=options.version,
        regions_written=regions_written, sections={},
        results_by_record_id={},
        config=options, job_id=job_id, page_title=page_title,
        records_without_regions=[],
        skipped_record_count=skipped_record_count,
        svg_tooltip=svg_tooltip, get_region_css=js.get_region_css,
        as_js_url=as_js_url, tta_name=tta.__name__, tfbs_name=tfbs.__name__, legends=LEGENDS,
        lazy_loading=True,
    )
    regions_content = _strip_leading_whitespace(regions_content)
    with open(os.path.join(options.output_dir, "regions.html"), "w", encoding="utf-8") as fh:
        fh.write(regions_content)
    _write_region_page(options_layer, page_title, as_js_url, options.output_dir)
    _t_overview = _time.monotonic()

    dashboard_content, dashboard_data = generate_streaming_dashboard(
        sorted_records, options_layer, page_title,
        taxonomy_mapping=taxonomy_mapping,
        skipped_record_count=skipped_record_count,
        bins_mapping=bins_mapping,
    )
    dashboard_content = _strip_leading_whitespace(dashboard_content)
    with open(os.path.join(options.output_dir, "index.html"), "w", encoding="utf-8") as fh:
        fh.write(dashboard_content)
    if bins_mapping is not None:
        _write_bins_page(options_layer, page_title, dashboard_data["bgc_table"], bins_mapping,
                         options.output_dir)
    _t_dashboard = _time.monotonic()

    logging.info(
        "finalize-html timing: regions_index=%.1fs overview.html=%.1fs dashboard=%.1fs "
        "(total=%.1fs over %d records / %d regions)",
        _t_index - _t0, _t_overview - _t_index, _t_dashboard - _t_overview,
        _t_dashboard - _t0, len(sorted_records), regions_written,
    )


def finalize_html_output(lightweight_records: List[Dict[str, Any]],
                          record_layers_with_regions: List[RecordLayer],
                          record_layers_without_regions: List[RecordLayer],
                          results_by_record_id: Dict[str, Dict[str, ModuleResults]],
                          options: ConfigType, all_modules: List[AntismashModule],
                          taxonomy_mapping: Optional[Dict[str, str]] = None,
                          skipped_record_count: int = 0,
                          bins_mapping: Optional[BinsData] = None,
                          ) -> None:
    """ Streaming finalization: write the regions.js index, regions.html overview,
        and index.html dashboard after all records have been processed.

        Must be called after all generate_region_files_for_record() calls.
    """
    options_layer = OptionsLayer(options, all_modules)

    # Build the regions index from lightweight records
    regions_index: Dict[str, Any] = {"order": []}
    for light_record in lightweight_records:
        for light_region in light_record["regions"]:
            anchor = light_region["anchor"]
            regions_index[anchor] = light_region
            regions_index["order"].append(anchor)

    _write_regions_index(lightweight_records, regions_index, options.output_dir)

    # In streaming mode, _generate_html_sections_for_record() already ran
    # for every record, populating most_related_area as a side effect.
    # The html_sections dict itself is unused by overview.html with lazy_loading=True.
    # We only need a valid (possibly empty) dict for the template context.
    html_sections: Dict[str, Dict[int, List[HTMLSections]]] = {}

    regions_written = sum(len(rl.regions) for rl in record_layers_with_regions)
    job_id = os.path.basename(options.output_dir)
    page_title = options.output_basename
    if options.html_title:
        page_title = options.html_title

    svg_tooltip = _build_svg_tooltip()
    as_js_url = build_antismash_js_url(options)

    template = FileTemplate(os.path.join(TEMPLATE_PATH, "overview.html"))
    regions_content = template.render(
        records=record_layers_with_regions, options=options_layer,
        version=options.version,
        regions_written=regions_written, sections=html_sections,
        results_by_record_id=results_by_record_id,
        config=options, job_id=job_id, page_title=page_title,
        records_without_regions=record_layers_without_regions,
        skipped_record_count=skipped_record_count,
        svg_tooltip=svg_tooltip, get_region_css=js.get_region_css,
        as_js_url=as_js_url, tta_name=tta.__name__, tfbs_name=tfbs.__name__, legends=LEGENDS,
        lazy_loading=True,
    )
    regions_content = _strip_leading_whitespace(regions_content)
    with open(os.path.join(options.output_dir, "regions.html"), "w", encoding="utf-8") as fh:
        fh.write(regions_content)
    _write_region_page(options_layer, page_title, as_js_url, options.output_dir)

    # Generate the dashboard
    dashboard_content, dashboard_data = generate_dashboard(
        record_layers_with_regions, record_layers_without_regions,
        options_layer, page_title, taxonomy_mapping=taxonomy_mapping,
        skipped_record_count=skipped_record_count,
        bins_mapping=bins_mapping,
    )
    dashboard_content = _strip_leading_whitespace(dashboard_content)
    with open(os.path.join(options.output_dir, "index.html"), "w", encoding="utf-8") as fh:
        fh.write(dashboard_content)
    if bins_mapping is not None:
        _write_bins_page(options_layer, page_title, dashboard_data["bgc_table"], bins_mapping,
                         options.output_dir)


def generate_webpage(records: List[Record], results: List[Dict[str, ModuleResults]],
                     options: ConfigType, all_modules: List[AntismashModule],
                     skipped_record_count: int = 0,
                     legends: list[LegendBase] | None = None,
                     ) -> str:
    """ Generates the HTML itself """

    if legends is None:
        legends = LEGENDS

    # Phase 1: Build all data structures (sequential)
    json_records, js_results = build_json_data(records, results, options, all_modules)

    lightweight_records, regions_index, per_region_json = _build_regions_index(json_records)
    _write_regions_index(lightweight_records, regions_index, options.output_dir)

    template = FileTemplate(os.path.join(TEMPLATE_PATH, "overview.html"))

    options_layer = OptionsLayer(options, all_modules)
    record_layers_with_regions, record_layers_without_regions, results_by_record_id = \
        _build_record_layers(records, results, options_layer)

    regions_written = sum(len(record.get_regions()) for record in records)
    job_id = os.path.basename(options.output_dir)
    page_title = options.output_basename
    if options.html_title:
        page_title = options.html_title

    html_sections = generate_html_sections(record_layers_with_regions, results_by_record_id, options)

    svg_tooltip = _build_svg_tooltip()

    as_js_url = build_antismash_js_url(options)

    content = template.render(records=record_layers_with_regions, options=options_layer,
                              version=options.version,
                              regions_written=regions_written, sections=html_sections,
                              results_by_record_id=results_by_record_id,
                              config=options, job_id=job_id, page_title=page_title,
                              records_without_regions=record_layers_without_regions,
                              skipped_record_count=skipped_record_count,
                              svg_tooltip=svg_tooltip, get_region_css=js.get_region_css,
<<<<<<< HEAD
                              as_js_url=as_js_url, tta_name=tta.__name__, tfbs_name=tfbs.__name__,
                              lazy_loading=True, legends=legends,
=======
                              as_js_url=as_js_url, legends=legends, gbk_output=gbk_output,
                              filter_data=filter_data,
>>>>>>> upstream/master
                              )

    _write_region_page(options_layer, page_title, as_js_url, options.output_dir)

    # Phase 2: Render HTML and write compressed data file
    _write_all_region_data(record_layers_with_regions, per_region_json, js_results,
                           results_by_record_id, html_sections, options, options_layer, svg_tooltip)

    return content, record_layers_with_regions, record_layers_without_regions, options_layer, page_title


def generate_dashboard(record_layers_with_regions: List[RecordLayer],
                       record_layers_without_regions: List[RecordLayer],
                       options_layer: OptionsLayer, page_title: str,
                       taxonomy_mapping: Optional[Dict[str, str]] = None,
                       skipped_record_count: int = 0,
                       bins_mapping: Optional[BinsData] = None,
                       ) -> Tuple[str, Dict[str, Any]]:
    """ Generates the dashboard HTML page.

        Must be called AFTER generate_webpage / generate_html_sections,
        because those populate most_related_area on each RegionLayer.

        Returns:
            a tuple of the page content and the dashboard data it was built from
    """
    from antismash.outputs.html.dashboard import build_dashboard_data

    template = FileTemplate(os.path.join(TEMPLATE_PATH, "dashboard.html"))
    data = build_dashboard_data(record_layers_with_regions, record_layers_without_regions,
                                taxonomy_mapping=taxonomy_mapping or {},
                                skipped_record_count=skipped_record_count,
                                bins_mapping=bins_mapping)
    has_taxonomy = bool(taxonomy_mapping)

    content = template.render(
        options=options_layer,
        page_title=page_title,
        data=data,
        dashboard_json=_script_json(data),
        has_taxonomy=has_taxonomy,
        has_bins=data["has_bins"],
        has_bin_quality=data["has_bin_quality"],
    )
    return content, data


def find_plugins_for_cluster(plugins: List[AntismashModule],
                             cluster: Dict[str, Any]) -> List[AntismashModule]:
    "Find a specific plugin responsible for a given gene cluster type"
    products = cluster['products']
    categories = set(cluster['product_categories'])
    handlers = []
    for plugin in plugins:
        if not hasattr(plugin, 'will_handle'):
            continue
        if plugin.will_handle(products, categories):
            handlers.append(plugin)
    return handlers
