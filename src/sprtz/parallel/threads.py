from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from dataclasses import dataclass
import os
from typing import Callable, Literal, Sequence, TypeVar


T = TypeVar("T")
R = TypeVar("R")

ThreadMode = Literal["serial", "threads", "processes", "auto"]


@dataclass(frozen=True)
class ThreadContext:
    """Shared-memory execution context with a serial fallback."""

    mode: ThreadMode = "serial"
    workers: int = 1
    chunk_size: int | None = None

    @property
    def active(self) -> bool:
        return self.mode in {"threads", "processes"} and self.workers > 1

    def map(self, fn: Callable[[T], R], items: Sequence[T]) -> list[R]:
        if not self.active or len(items) <= 1:
            return [fn(item) for item in items]
        if self.mode == "processes":
            with ProcessPoolExecutor(max_workers=self.workers) as pool:
                return list(pool.map(fn, items, chunksize=self.chunk_size or 1))
        with ThreadPoolExecutor(max_workers=self.workers) as pool:
            return list(pool.map(fn, items))


def get_thread_context(mode: ThreadMode = "auto", workers: int | None = None) -> ThreadContext:
    """Return a deterministic shared-memory context.

    ``auto`` reads ``SPRITZ_THREADS`` before falling back to ``os.cpu_count``.
    The returned context is serial when the selected worker count is one.
    """

    normalized = str(mode or "auto").strip().lower()
    if normalized not in {"serial", "threads", "processes", "auto"}:
        raise ValueError("thread backend must be serial, threads, processes, or auto")
    if normalized == "serial":
        return ThreadContext("serial", 1)

    cpu_count = os.cpu_count() or 1
    env_workers = int(os.environ.get("SPRITZ_THREADS", "0") or 0)
    selected = max(1, int(workers or env_workers or cpu_count))
    if normalized == "auto":
        normalized = "threads" if selected > 1 else "serial"
    return ThreadContext(normalized, selected)


# Rank-local worker threads for NumPy kernels that split independent slabs
# (for example the per-(time, level) planes of the SpritzMet mass-consistency
# solver).  NumPy releases the GIL inside large array operations, so these
# threads run concurrently.  The default of one thread keeps serial runs
# unchanged; results never depend on the thread count because every slab is
# computed with the same operations in the same order.
_KERNEL_THREADS = 1


def set_kernel_threads(workers: int | None) -> int:
    """Set the rank-local kernel thread count and return the previous one."""
    global _KERNEL_THREADS
    previous = _KERNEL_THREADS
    _KERNEL_THREADS = max(1, int(workers or 1))
    return previous


def kernel_threads() -> int:
    """Return the rank-local kernel thread count (1 means serial)."""
    return _KERNEL_THREADS


def map_slabs(fn: Callable[[slice], None], n_items: int, workers: int | None = None) -> None:
    """Call ``fn`` on contiguous slices covering ``range(n_items)``.

    Runs serially for one worker or one item; otherwise on a thread pool with
    at most ``workers`` balanced slices.
    """
    count = max(1, min(int(workers or kernel_threads()), n_items))
    if count <= 1:
        fn(slice(0, n_items))
        return
    bounds = [n_items * index // count for index in range(count + 1)]
    slices = [slice(bounds[index], bounds[index + 1]) for index in range(count)]
    with ThreadPoolExecutor(max_workers=count, thread_name_prefix="sprtz-kernel") as pool:
        for future in [pool.submit(fn, item) for item in slices]:
            future.result()
