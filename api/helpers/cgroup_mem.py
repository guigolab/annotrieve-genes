"""How full the container's memory limit is, for the runner (cgroup v2, then v1)."""
from __future__ import annotations

from pathlib import Path

_V2 = ("/sys/fs/cgroup/memory.current", "/sys/fs/cgroup/memory.max", "/sys/fs/cgroup/memory.stat",
       "inactive_file")
_V1 = ("/sys/fs/cgroup/memory/memory.usage_in_bytes", "/sys/fs/cgroup/memory/memory.limit_in_bytes",
       "/sys/fs/cgroup/memory/memory.stat", "total_inactive_file")
_NO_LIMIT = 1 << 60          # cgroup v1 reports a huge number when there is no limit


def _stat(path: str, key: str) -> int:
    for line in Path(path).read_text().splitlines():
        name, _, value = line.partition(" ")
        if name == key:
            return int(value)
    return 0


def memory_fraction() -> float | None:
    """Used share of the container's limit (0..1), or None when it cannot be told (no limit, not
    in a container, files unreadable). Cache the kernel can drop (inactive files) does not count;
    ``/dev/shm`` does."""
    for current, limit, stat, inactive in (_V2, _V1):
        try:
            cap = Path(limit).read_text().strip()
            if cap == "max" or int(cap) >= _NO_LIMIT:
                return None
            used = int(Path(current).read_text()) - _stat(stat, inactive)
            return max(0.0, used / int(cap))
        except (OSError, ValueError):
            continue
    return None
