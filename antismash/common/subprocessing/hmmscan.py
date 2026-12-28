# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" A collection of functions for running hmmscan.
"""

from io import StringIO

<<<<<<< HEAD
from .base import execute, get_config, get_effective_cpus, SearchIO
=======
from .base import execute, get_config, QueryResult, SearchIO
>>>>>>> upstream/master


def _find_error(output: list[str]) -> str:
    """ Returns the most descriptive line in error output from hmmscan """
    # is there a line that explicitly starts with the error logging?
    for i, line in enumerate(output):
        if line.startswith("Error:"):
            if i + 1 < len(output):
                return f"{line.strip()} {output[i + 1].strip()}"
            return line.strip()
    # if not, take the first non-empty line
    for line in output:
        line = line.strip()
        if line:
            return line
    # in the worst case, return a default
    return "unknown error"


<<<<<<< HEAD
def run_hmmscan(target_hmmfile: str, query_sequence: str, opts: List[str] = None,
                results_file: str = None, force_single_core: bool = False,
                timeout: int = None) -> list[SearchIO._model.query.QueryResult]:
=======
def run_hmmscan(target_hmmfile: str, query_sequence: str, opts: list[str] | None = None,
                results_file: str | None = None) -> list[QueryResult]:
>>>>>>> upstream/master
    """ Runs hmmscan on the inputs and return a list of QueryResults

        Arguments:
            target_hmmfile: the path to a HMM file to use in scanning
            query_sequence: a string containing input sequences in fasta format
            opts: a list of extra arguments to pass to hmmscan, or None
            results_file: a path to keep a copy of hmmscan results in, if provided
            force_single_core: if True, only use 1 CPU core regardless of config
            timeout: maximum time in seconds to wait for hmmscan to complete (default: None)

        Returns:
            a list of QueryResults as parsed from hmmscan output by SearchIO

    """
    if not query_sequence:
        raise ValueError("Cannot run hmmscan on empty sequence")

    config = get_config()
<<<<<<< HEAD
=======
    command = [config.executables.hmmscan.path, "--cpu", str(config.cpus), "--nobias"]
>>>>>>> upstream/master

    if getattr(config, "hmmer_engine", "subprocess") == "pyhmmer":
        from antismash.common.subprocessing import _pyhmmer_backend
        return _pyhmmer_backend.run_hmmscan_pyhmmer(target_hmmfile, query_sequence, opts=opts,
                                                    force_single_core=force_single_core)

    # Check if the binary supports multithreading
    supports_multithreading = " --cpu " in run_hmmscan_help()

    # Use only 1 core if force_single_core is True, or if inside a parallel worker
    cpu_count = 1 if force_single_core else get_effective_cpus()

    command = [config.executables.hmmscan, "--cpu", str(cpu_count), "--nobias"]

    # Remove CPU flag if multithreading is not supported
    if not supports_multithreading:
        command = command[0:1] + command[3:]

    if opts is not None:
        command.extend(opts)
    command.extend([target_hmmfile, '-'])

    result = execute(command, stdin=query_sequence, timeout=timeout)
    if not result.successful():
        raise RuntimeError("".join([
            f"hmmscan returned {result.return_code}: ",
            f"'{_find_error((result.stderr or result.stdout).splitlines())}'",
            f" while scanning {query_sequence[:100]!r}...",
        ]))
    if results_file is not None:
        with open(results_file, "w", encoding="utf-8") as handle:
            handle.write(result.stdout)

    return list(SearchIO.parse(StringIO(result.stdout), 'hmmer3-text'))


def run_hmmscan_help() -> str:
    """ Get the help output of hmmscan """
    # cache results
    help_text = getattr(run_hmmscan_help, 'help_text', '')
    if help_text:
        return help_text

    hmmscan = get_config().executables.hmmscan.path
    command = [
        hmmscan,
        "-h",
    ]

    help_text = execute(command).stdout
    if not help_text.startswith("# hmmscan"):
        raise RuntimeError(f"unexpected output from hmmscan: {hmmscan}, check path")

    setattr(run_hmmscan_help, 'help_text', help_text)
    return help_text


def run_hmmscan_version() -> str:
    """ Get the version of the hmmscan """
    version_line = run_hmmscan_help().split('\n')[1]
    version = version_line.split()[2]
    get_config().executables.hmmscan.update_version(version)
    return version
