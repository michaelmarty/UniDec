"""Launch executables and capture native run diagnostics."""

import os
import subprocess


def _run_executable(call, silent, cwd):
    if not silent:
        print("System Call:", call)
    return subprocess.run(call, shell=False, capture_output=True, text=True, cwd=cwd)


def _captured_diagnostic(result):
    return "\n".join(part.strip() for part in (result.stdout, result.stderr) if part.strip())


def native_diagnostic_excerpt(diagnostic):
    """Keep the first and last parts of a native diagnostic within 2 KiB."""
    encoded = diagnostic.strip().encode("utf-8", errors="replace")
    if len(encoded) <= 2048:
        return encoded.decode("utf-8")
    marker = "\n[diagnostic truncated]\n"
    edge = (2048 - len(marker)) // 2
    return (
        encoded[:edge].decode("utf-8", errors="ignore")
        + marker
        + encoded[-edge:].decode("utf-8", errors="ignore")
    )


def exe_call(call, silent=False, cwd=None, return_diagnostics=False):
    """
    Run the binary specified in the call.

    :param call: Call arguments to be passed to the executable
    :param silent: If False, prints the standard output of the executable
    :param cwd: Working directory for the executable
    :param return_diagnostics: Whether to also return the captured diagnostic text
    :return: Exit code, or (exit code, diagnostics) if return_diagnostics is True
    """
    result = _run_executable(call, silent, cwd)
    out = result.returncode
    if not silent:
        print(result.stdout)
    if return_diagnostics:
        return out, _captured_diagnostic(result)
    return out


UNIDEC_EXIT_NO_SIGNAL = 51  # Matches the native single-spectrum CLI.


def unidec_call(config, silent=False, conv=False, **kwargs):
    """
    Run the unidec binary specified by exepath with the configuration file specified by configfile.
    With silent=False (default), echo successful stdout or a failure excerpt.
    Captured diagnostics are available on config.last_native_diagnostic.

    The binary is run as a commandline subprocess with a call of (for example):

    unidec.exe conf.dat

    :param config: Config object
    :param silent: Whether to print the output of exepath to the standard out
    :param conv: Whether to call the convolution function only rather than the standard deconvolution
    :param kwargs: Not used
    :return: Exit code of the executable. UNIDEC_EXIT_NO_SIGNAL means blank outputs were written.
    """

    confname = os.path.abspath(config.confname)
    directory, basename = os.path.split(confname)
    config_arg = confname
    # The native Windows executable receives paths in the system code page.
    # Use the Unicode working directory supplied by subprocess for managed files.
    if os.name == "nt":
        try:
            confname.encode("mbcs")
        except UnicodeEncodeError:
            config_arg = basename
    call = [config.UniDecPath, config_arg]
    #
    # if config.autotune:
    #     call.append("-autotune")

    if conv:
        call.append("-conv")

    result = _run_executable(call, silent, directory)
    config.last_native_diagnostic = _captured_diagnostic(result)
    config.last_native_stderr = result.stderr.strip() if result.returncode else ""
    if not silent:
        if result.returncode == 0:
            print(result.stdout)
        else:
            excerpt = native_diagnostic_excerpt(config.last_native_stderr or result.stdout)
            if excerpt:
                print(excerpt)
    return result.returncode
