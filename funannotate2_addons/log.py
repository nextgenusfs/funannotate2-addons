import logging
import os
import platform
import tracemalloc

from . import __version__
from .utilities import human_readable_size

LOGGER_NAME = "funannotate2_addons"


class CustomFormatter(logging.Formatter):
    green = "\033[92m"
    grey = "\x1b[38;20m"
    yellow = "\x1b[33;20m"
    red = "\x1b[31;20m"
    bold_red = "\x1b[31;1m"
    reset = "\x1b[0m"
    end = "\033[0m"
    date_format = green + "%(asctime)s " + end
    msg_format = "%(message)s"

    FORMATS = {
        logging.DEBUG: date_format + grey + msg_format + reset,
        logging.INFO: date_format + grey + msg_format + reset,
        logging.WARNING: date_format + yellow + msg_format + reset,
        logging.ERROR: date_format + red + msg_format + reset,
        logging.CRITICAL: date_format + bold_red + msg_format + reset,
    }
    FORMATTERS = {
        level: logging.Formatter(fmt, datefmt="[%b %d %I:%M %p]")
        for level, fmt in FORMATS.items()
    }

    def format(self, record):
        formatter = self.FORMATTERS.get(record.levelno, self.FORMATTERS[logging.INFO])
        return formatter.format(record)


class FileFormatter(logging.Formatter):
    file_format = "%(asctime)s %(message)s"

    FILE_FORMATS = {
        logging.DEBUG: file_format,
        logging.INFO: file_format,
        logging.WARNING: file_format,
        logging.ERROR: file_format,
        logging.CRITICAL: file_format,
    }
    FORMATTERS = {
        level: logging.Formatter(fmt, datefmt="[%b %d %I:%M %p]")
        for level, fmt in FILE_FORMATS.items()
    }

    def format(self, record):
        formatter = self.FORMATTERS.get(record.levelno, self.FORMATTERS[logging.INFO])
        return formatter.format(record)


def _clear_handlers(logger):
    for handler in list(logger.handlers):
        logger.removeHandler(handler)
        try:
            handler.close()
        except Exception:
            pass


def startLogging(logfile=False, trace_memory=False):
    """
    Start logging with a custom formatter and optional file handler.

    Configures the package-level ``funannotate2_addons`` logger so child module
    loggers inherit handlers consistently. Existing handlers are cleared and
    closed before attaching new ones so calling this with a ``logfile`` always
    activates file logging without duplicating lines or leaking descriptors.

    Parameters:
    - logfile (str, optional): Path to a log file. If provided, logs will be written to this file.
    - trace_memory (bool, optional): Enable ``tracemalloc`` memory tracing (default is False).

    Returns:
    - logging.Logger: Configured package logger object.
    """
    if trace_memory and not tracemalloc.is_tracing():
        tracemalloc.start()

    logger = logging.getLogger(LOGGER_NAME)
    logger.setLevel(logging.DEBUG)
    logger.propagate = False
    _clear_handlers(logger)

    sth = logging.StreamHandler()
    sth.setLevel(logging.INFO)
    sth.setFormatter(CustomFormatter())
    logger.addHandler(sth)

    if logfile:
        log_dir = os.path.dirname(logfile)
        if log_dir:
            os.makedirs(log_dir, exist_ok=True)
        # remove if exists else will just keep appending
        if os.path.isfile(logfile):
            os.remove(logfile)
        fhnd = logging.FileHandler(logfile)
        fhnd.setLevel(logging.DEBUG)
        fhnd.setFormatter(FileFormatter())
        logger.addHandler(fhnd)

    system_info(logger.info)
    return logger


def system_info(log):
    """
    Log system information including Python and funannotate2-addons versions.

    Parameters:
    - log (function): A logging function to output the system information.

    Returns:
    - None
    """
    log(
        "Python v{}; funannotate2-addons v{}".format(
            platform.python_version(),
            __version__,
        )
    )


def finishLogging(log, module):
    """
    Stop memory tracing if active, log peak memory usage, and close handlers.

    Parameters:
    - log (function): A function used for logging messages.
    - module (str): The name of the module that has finished execution.

    Returns:
    - None
    """
    if tracemalloc.is_tracing():
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
    else:
        peak = 0
    log(
        "{} module finished: peak memory usage={}".format(
            module, human_readable_size(peak)
        )
    )
    _clear_handlers(logging.getLogger(LOGGER_NAME))
