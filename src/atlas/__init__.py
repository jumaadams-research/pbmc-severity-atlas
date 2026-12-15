"""pbmc-severity-atlas: cross-study immune atlas with a reusable reference model."""
import os as _os

__version__ = "1.0.0"

# Container CPU limits are often lower than os.cpu_count(); numba refuses more
# threads than it may use, which breaks pynndescent inside scanpy.
try:
    _n = len(_os.sched_getaffinity(0))
except AttributeError:  # macOS
    _n = _os.cpu_count() or 1
_os.environ.setdefault("NUMBA_NUM_THREADS", str(_n))
try:
    import scanpy as _sc
    _sc.settings.n_jobs = _n
except Exception:  # pragma: no cover
    pass
