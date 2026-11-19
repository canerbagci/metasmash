# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

"""Tests for zipping the output directory."""

import os
from tempfile import TemporaryDirectory
from unittest import mock
import zipfile

from antismash.main import zip_output_dir


def _write(path: str, content: bytes) -> None:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "wb") as handle:
        handle.write(content)


def test_zip_output_dir():
    files = {
        "index.html": b"<html>" * 100,
        "rec.region001.gbk": b"LOCUS " * 100,
        "regions_data/0001.js": b"var x = 'H4sI';",
        "regions/r1c1.js": b"all_regions = {};" * 50,
        "images/logo.png": b"\x89PNG",
        "out.json.gz": b"\x1f\x8b",
    }
    with TemporaryDirectory() as out:
        for name, content in files.items():
            _write(os.path.join(out, name), content)
        _write(os.path.join(out, "run.zip.part"), b"stale")
        zip_path = os.path.join(out, "run.zip")

        zip_output_dir(out, zip_path)

        assert not os.path.exists(zip_path + ".part")
        with zipfile.ZipFile(zip_path) as handle:
            infos = {info.filename: info for info in handle.infolist() if not info.is_dir()}
            assert set(infos) == set(files)
            for name, content in files.items():
                assert handle.read(name) == content
        stored = {name for name, info in infos.items() if info.compress_type == zipfile.ZIP_STORED}
        assert stored == {"regions_data/0001.js", "images/logo.png", "out.json.gz"}


def test_zip_output_dir_uses_fast_compression():
    with TemporaryDirectory() as out:
        _write(os.path.join(out, "a.gbk"), b"LOCUS")
        with mock.patch("zipfile.ZipFile", wraps=zipfile.ZipFile) as patched:
            zip_output_dir(out, os.path.join(out, "run.zip"))
    assert patched.call_args.kwargs["compresslevel"] == 1
