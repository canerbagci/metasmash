# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Helpers for reading the per-region data that the HTML output stores in
    compressed regions_data bundles instead of in the HTML pages themselves.
"""

import base64
import gzip
import json
import os
from typing import Any

from antismash.outputs.html.generator import REGIONS_DATA_DIR


def read_bundle_index(output_dir: str) -> dict[str, int]:
    """ Reads regions_data/index.js, which maps each region anchor to the
        number of the bundle holding its data
    """
    with open(os.path.join(output_dir, REGIONS_DATA_DIR, "index.js"), encoding="utf-8") as handle:
        content = handle.read()
    prefix = "var _regionsDataIndex = "
    assert content.startswith(prefix)
    return json.loads(content[len(prefix):].rstrip().rstrip(";"))


def read_bundled_region(output_dir: str, anchor: str) -> dict[str, Any]:
    """ Decodes one region's payload from its bundle, as lazy_loader.js does """
    bundle = read_bundle_index(output_dir)[anchor]
    bundle_path = os.path.join(output_dir, REGIONS_DATA_DIR, f"{bundle:04d}.js")
    with open(bundle_path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(f'_regionsData["{anchor}"] = "'):
                encoded = line.split('"')[3]
                return json.loads(gzip.decompress(base64.b64decode(encoded)))
    raise AssertionError(f"{anchor} not in bundle {bundle}")


def get_region_html(output_dir: str) -> str:
    """ Returns the detail HTML of every region in an output directory, joined.
        This is where module sections (e.g. lanthipeptide or NRPS/PKS details)
        end up, since index.html is the dashboard.
    """
    anchors = read_bundle_index(output_dir)
    assert anchors, "no regions in the HTML output"
    return "\n".join(read_bundled_region(output_dir, anchor)["html"] for anchor in anchors)
