"""g2elin-core: Python core for the G2ELin power-system analysis toolbox."""

import re as _re
from pathlib import Path as _Path


def _read_version() -> str:
    """The version lives only in ``python/pyproject.toml``. From a source tree
    (editable install, Docker image) read it there, so it is never stale;
    otherwise fall back to the installed package metadata."""
    pyproject = _Path(__file__).resolve().parents[2] / "pyproject.toml"
    if pyproject.is_file():
        m = _re.search(r'^version\s*=\s*"([^"]+)"', pyproject.read_text(encoding="utf-8"), _re.M)
        if m:
            return m.group(1)
    from importlib.metadata import PackageNotFoundError, version

    try:
        return version("g2elin-core")
    except PackageNotFoundError:
        return "unknown"


__version__ = _read_version()
