import logging
import sys

logger = logging.getLogger("pytximeta")
if not logger.handlers:
    _handler = logging.StreamHandler(sys.stderr)
    _handler.setFormatter(logging.Formatter("%(message)s"))
    logger.addHandler(_handler)
    logger.setLevel(logging.INFO)
    logger.propagate = False


def message(msg: str) -> None:
    """Equivalent of R's message(): informational output to stderr."""
    logger.info(msg)
