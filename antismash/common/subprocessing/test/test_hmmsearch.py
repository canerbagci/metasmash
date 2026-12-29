# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

import unittest
from unittest.mock import patch

from antismash.common import subprocessing
from antismash.common.subprocessing import hmmsearch

from .helpers import DummyConfig, DummyResult


class TestOptions(unittest.TestCase):
    def setUp(self):
        config = DummyConfig(paths={"hmmsearch": "/some/non-path"})
        self.config = config
        patcher = patch.object(hmmsearch, "get_config", return_value=config)
        patcher.start()
        self.addCleanup(patcher.stop)
        # metaSMASH splits searches over workers when more than one cpu is available
        patcher = patch.object(hmmsearch, "get_effective_cpus", return_value=1)
        patcher.start()
        self.addCleanup(patcher.stop)

    def run_search(self, opts=None):
        with (
            patch.object(hmmsearch, "execute", return_value=DummyResult()) as mocked_execute,
            patch.object(hmmsearch.SearchIO, "parse", return_value=iter([])),
        ):
            subprocessing.run_hmmsearch("query.hmm", ">target\nAAAA", opts=opts)
        mocked_execute.assert_called_once()
        return mocked_execute.call_args[0][0]

    def test_opts_passed_through(self):
        opts = ["-E", "0.1", "--domE", "0.01"]
        command = self.run_search(opts=opts)
        # options must come before the positional query and target arguments
        hmm_index = command.index("query.hmm")
        assert command[hmm_index - len(opts):hmm_index] == opts
        assert command[hmm_index + 1:] == ["-"]

    def test_no_opts(self):
        default = self.run_search()
        assert self.run_search(opts=[]) == default
        assert "-E" not in default
        assert default[-2:] == ["query.hmm", "-"]

    def test_opts_passed_to_parallel_workers(self):
        opts = ["-E", "0.1"]
        with (
            patch.object(hmmsearch, "get_effective_cpus", return_value=4),
            patch.object(hmmsearch, "parallel_function", return_value=[[], []]) as mocked,
        ):
            subprocessing.run_hmmsearch("query.hmm", ">a\nAAAA\n>b\nCCCC", opts=opts)
        args = mocked.call_args[0][1]
        assert len(args) == 2
        assert all(arg[-1] == opts for arg in args)

    def test_pyhmmer_with_opts_uses_hmmsearch(self):
        # the pyhmmer backend maps no extra options for hmmsearch
        self.config.hmmer_engine = "pyhmmer"
        with patch("antismash.common.subprocessing._pyhmmer_backend.run_hmmsearch_pyhmmer") as backend:
            command = self.run_search(opts=["-E", "0.1"])
        backend.assert_not_called()
        assert "-E" in command

    def test_pyhmmer_without_opts_uses_backend(self):
        self.config.hmmer_engine = "pyhmmer"
        with patch("antismash.common.subprocessing._pyhmmer_backend.run_hmmsearch_pyhmmer",
                   return_value=["sentinel"]) as backend:
            result = subprocessing.run_hmmsearch("query.hmm", ">target\nAAAA")
        backend.assert_called_once()
        assert result == ["sentinel"]
