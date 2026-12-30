import contextlib
import errno
import os
import shlex
import shutil
import signal
import subprocess
import sys
from typing import List, Union
from urllib.request import urlopen


def log_command(cmd: Union[List[str], str]) -> None:
    """
    Log a command to the terminal in a user-friendly format.

    Args:
        cmd: The command to log, either as a list of arguments or a string.
    """
    if isinstance(cmd, list):
        formatted_cmd = " ".join(shlex.quote(str(arg)) for arg in cmd)
    else:
        formatted_cmd = str(cmd)

    print(f"\033[1;36m[COMMAND]\033[0m {formatted_cmd}")


def memorycheck():
    """Return total physical memory in GiB."""
    try:
        mem_bytes = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
        if mem_bytes > 0:
            return mem_bytes / (1024.0**3)
    except (ValueError, AttributeError, OSError):
        pass

    try:
        out = subprocess.check_output(
            ["sysctl", "-n", "hw.memsize"], text=True, stderr=subprocess.DEVNULL
        )
        mem_bytes = int(out.strip())
        if mem_bytes > 0:
            return mem_bytes / (1024.0**3)
    except (subprocess.SubprocessError, OSError, ValueError):
        pass

    try:
        with open("/proc/meminfo", "r") as fh:
            for line in fh:
                if line.startswith("MemTotal:"):
                    mem_kib = int(line.split()[1])
                    return mem_kib / (1024.0**2)
    except (OSError, ValueError, IndexError):
        pass

    return 0.0


def human_readable_size(size, decimal_places=2):
    """
    Convert a size in bytes to a human-readable string representation.

    Parameters:
    - size (float): The size in bytes to convert.
    - decimal_places (int, optional): The number of decimal places to include in the output (default is 2).

    Returns:
    - str: A string representing the size in a human-readable format with the appropriate unit.
    """
    for unit in ["B", "KiB", "MiB", "GiB", "TiB", "PiB"]:
        if size < 1024.0 or unit == "PiB":
            break
        size /= 1024.0
    return f"{size:.{decimal_places}f} {unit}"


def download(url, name, wget=False, timeout=60):
    """
    Download a file from a given URL.

    Parameters:
    - url (str): The URL of the file to download.
    - name (str): The name to save the downloaded file as.
    - wget (bool, optional): Flag to use ``wget`` for downloading (default is False).
    - timeout (int, optional): Network timeout in seconds for urllib downloads (default is 60).

    Returns:
    None
    """
    if wget:
        cmd = ["wget", "-O", name, "-t", "2", "-c", url]
        subprocess.run(cmd, check=True)
    else:
        try:
            with urlopen(url, timeout=timeout) as u, open(name, "wb") as f:
                shutil.copyfileobj(u, f, length=8192)
        except Exception:
            if os.path.exists(name):
                try:
                    os.remove(name)
                except OSError:
                    pass
            raise


def runprocess(cmd, stdout=False, stderr=False, cwd=".", debug=False):
    with contextlib.ExitStack() as stack:
        if not stdout and not stderr:
            stdout_dest = subprocess.PIPE
            stderr_dest = subprocess.PIPE
        elif stdout and not stderr:
            stdout_dest = stack.enter_context(open(stdout, "w"))
            stderr_dest = subprocess.PIPE
        elif not stdout and stderr:
            stdout_dest = subprocess.PIPE
            stderr_dest = stack.enter_context(open(stderr, "w"))
        elif stdout == stderr:
            outfile = stack.enter_context(open(stdout, "w"))
            stdout_dest = outfile
            stderr_dest = outfile
        else:
            stdout_dest = stack.enter_context(open(stdout, "w"))
            stderr_dest = stack.enter_context(open(stderr, "w"))

        proc = subprocess.Popen(cmd, cwd=cwd, stdout=stdout_dest, stderr=stderr_dest)
        out_data, err_data = proc.communicate()

    if proc.returncode != 0:
        cmd_str = " ".join(str(x) for x in cmd) if isinstance(cmd, list) else str(cmd)
        sys.stderr.write("CMD ERROR: {}\n".format(cmd_str))
        if out_data:
            sys.stderr.write(out_data.decode("utf-8", errors="replace"))
        if err_data:
            sys.stderr.write(err_data.decode("utf-8", errors="replace"))
        sys.exit(1)
    if debug:
        if out_data:
            sys.stderr.write(out_data.decode("utf-8", errors="replace"))
        if err_data:
            sys.stderr.write(err_data.decode("utf-8", errors="replace"))


def execute(cmd, cwd="."):
    popen = subprocess.Popen(
        cmd,
        stdout=subprocess.PIPE,
        universal_newlines=True,
        stderr=subprocess.DEVNULL,
        cwd=cwd,
    )
    completed = False
    try:
        for stdout_line in iter(popen.stdout.readline, ""):
            yield stdout_line
        completed = True
    finally:
        if popen.stdout:
            popen.stdout.close()
        if not completed and popen.poll() is None:
            popen.terminate()
        return_code = popen.wait()
    if completed and return_code:
        raise subprocess.CalledProcessError(return_code, cmd)


def execute_timeout(cmd, timeout=120):
    proc = subprocess.run(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        text=True,
        timeout=timeout,
    )
    if proc.returncode != 0:
        raise subprocess.CalledProcessError(proc.returncode, cmd)
    for stdout_line in proc.stdout.splitlines(keepends=True):
        yield stdout_line


def check_inputs(inputs):
    for filename in inputs:
        if not is_file(filename):
            raise FileNotFoundError(errno.ENOENT, os.strerror(errno.ENOENT), filename)


def is_file(f):
    return os.path.isfile(f)


def which2(program):
    def is_exe(fpath):
        return os.path.isfile(fpath) and os.access(fpath, os.X_OK)

    fpath, _ = os.path.split(program)
    if fpath:
        if is_exe(program):
            return program
    else:
        for path in os.environ.get("PATH", "").split(os.pathsep):
            path = path.strip('"')
            if not path:
                continue
            exe_file = os.path.join(path, program)
            if is_exe(exe_file):
                return exe_file
    return None


class _PipeStream:
    """Wrap a subprocess pipe stream so closing it reaps the child process."""

    def __init__(self, proc, stream):
        self._proc = proc
        self._stream = stream

    def __getattr__(self, name):
        return getattr(self._stream, name)

    def __iter__(self):
        return iter(self._stream)

    def __next__(self):
        return next(self._stream)

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False

    def close(self):
        if self._stream is not None and not self._stream.closed:
            self._stream.close()
        if self._proc is not None and self._proc.poll() is None:
            self._proc.wait()


def open_pipe(command, mode="r", buff=1024 * 1024):
    if "r" in mode:
        proc = subprocess.Popen(
            command,
            shell=True,
            bufsize=buff,
            stdout=subprocess.PIPE,
            universal_newlines=True,
            preexec_fn=lambda: signal.signal(signal.SIGPIPE, signal.SIG_DFL),
        )
        return _PipeStream(proc, proc.stdout)
    elif "w" in mode:
        proc = subprocess.Popen(
            command,
            shell=True,
            bufsize=buff,
            universal_newlines=True,
            stdin=subprocess.PIPE,
        )
        return _PipeStream(proc, proc.stdin)
    return None


NORMAL = 0
PROCESS = 1
PARALLEL = 2


def open_bz2(filename, mode="r", buff=1024 * 1024, external=PARALLEL):
    if external is None or external == NORMAL:
        import bz2

        text_mode = "rt" if "r" in mode else "wt"
        return bz2.open(filename, text_mode)
    quoted = shlex.quote(filename)
    if external == PROCESS:
        if not which2("bzip2"):
            return open_bz2(filename, mode, buff, NORMAL)
        if "r" in mode:
            return open_pipe("bzip2 -dc " + quoted, mode, buff)
        elif "w" in mode:
            return open_pipe("bzip2 > " + quoted, mode, buff)
    elif external == PARALLEL:
        if not which2("pbzip2"):
            return open_bz2(filename, mode, buff, PROCESS)
        if "r" in mode:
            return open_pipe("pbzip2 -dc " + quoted, mode, buff)
        elif "w" in mode:
            return open_pipe("pbzip2 > " + quoted, mode, buff)
    return None


def open_gz(filename, mode="r", buff=1024 * 1024, external=PARALLEL):
    if external is None or external == NORMAL:
        import gzip

        text_mode = "rt" if "r" in mode else "wt"
        return gzip.open(filename, text_mode)
    quoted = shlex.quote(filename)
    if external == PROCESS:
        if not which2("gzip"):
            return open_gz(filename, mode, buff, NORMAL)
        if "r" in mode:
            return open_pipe("gzip -dc " + quoted, mode, buff)
        elif "w" in mode:
            return open_pipe("gzip > " + quoted, mode, buff)
    elif external == PARALLEL:
        if not which2("pigz"):
            return open_gz(filename, mode, buff, PROCESS)
        if "r" in mode:
            return open_pipe("pigz -dc " + quoted, mode, buff)
        elif "w" in mode:
            return open_pipe("pigz > " + quoted, mode, buff)
    return None


def open_xz(filename, mode="r", buff=1024 * 1024, external=PARALLEL):
    if external is None or external == NORMAL:
        import lzma

        text_mode = "rt" if "r" in mode else "wt"
        return lzma.open(filename, text_mode)
    if not which2("xz"):
        return open_xz(filename, mode, buff, NORMAL)
    quoted = shlex.quote(filename)
    if "r" in mode:
        return open_pipe("xz -dc " + quoted, mode, buff)
    elif "w" in mode:
        return open_pipe("xz > " + quoted, mode, buff)
    return None


def zopen(filename, mode="r", buff=1024 * 1024, external=PARALLEL):
    """
    Open pipe, zipped, or unzipped file automagically.

    # external == 0: normal zip libraries
    # external == 1: (gzip, bzip2)
    # external == 2: (pigz, pbzip2)
    """
    if "r" in mode and "w" in mode:
        return None
    if filename.startswith("!"):
        return open_pipe(filename[1:], mode, buff)
    elif filename.endswith(".bz2"):
        return open_bz2(filename, mode, buff, external)
    elif filename.endswith(".gz"):
        return open_gz(filename, mode, buff, external)
    elif filename.endswith(".xz"):
        return open_xz(filename, mode, buff, external)
    else:
        return open(filename, mode, buff)
