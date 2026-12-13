"""Line-oriented progress for the fixed Kaggle notebook. No database or network calls."""

import math
import os
import threading
import time
from pathlib import Path


def duration(seconds):
    if seconds is None:
        return "--:--:--"
    minutes, seconds = divmod(math.ceil(max(0, seconds)), 60)
    hours, minutes = divmod(minutes, 60)
    return f"{hours:02}:{minutes:02}:{seconds:02}"


def pss_kib(path):
    for line in path.read_text().splitlines():
        if line.startswith("Pss:"):
            return int(line.split()[1])
    raise ValueError("PSS unavailable")


def snapshot(proc=Path("/proc")):
    """Linux coordinator and direct children. PSS shares mapped pages across workers."""
    try:
        children = set()
        for path in (proc / "self/task").glob("*/children"):
            try:
                children.update(path.read_text().split())
            except OSError:
                continue
        ticks = os.sysconf("SC_CLK_TCK")
        cpus = len(os.sched_getaffinity(0))
        times, memory = {}, []
        for pid in ["self", *children]:
            try:
                # After the parenthesized name, stat starts at field 3.
                fields = (proc / pid / "stat").read_text().rsplit(")", 1)[1].split()
                times[pid, fields[19]] = (int(fields[11]) + int(fields[12])) / ticks
                memory.append(int(fields[21]) * os.sysconf("SC_PAGE_SIZE"))
            except (OSError, ValueError, IndexError):
                continue
        if not times:
            return {}, 1, "RAM n/a"
        try:
            pss = sum(pss_kib(proc / pid / "smaps_rollup") for pid, _ in times)
            ram = f"RAM {pss / 2**20:.2f} GiB PSS"
        except (OSError, ValueError, IndexError):
            ram = f"RAM {sum(memory) / 2**30:.2f} GiB RSS sum"
        return times, max(1, cpus), ram
    except (AttributeError, OSError, ValueError):
        return {}, 1, "RAM n/a"


def metrics(previous, current, seconds):
    times, cpus, ram = current
    shared = previous.keys() & times.keys()
    cpu = "n/a"
    if shared and seconds > 0:
        used = sum(max(0, value - previous.get(key, 0)) for key, value in times.items())
        cpu = f"{100 * used / seconds / cpus:.1f}%"
    return f"Job CPU {cpu} | {ram}"


def status(name, unit, done, total, offset, elapsed, recent=None):
    """ETA is local to this phase. Resumed bytes never inflate measured throughput."""
    parts = [name]
    rate = (done - offset) / elapsed if elapsed > 0 else 0
    if unit == "bytes":
        amount = f"{done / 2**30:.3f}"
        if total:
            amount += f"/{total / 2**30:.3f}"
        parts.append(amount + " GiB")
        if recent is not None:
            rate = recent
        parts.append(f"{rate / 2**20:.2f} MiB/s")
    elif total:
        parts.append(f"{done}/{total} {unit}")
    if total:
        filled = min(10, 10 * done // total)
        parts.append(f"[{'#' * filled}{'-' * (10 - filled)}] {100 * done / total:.1f}%")
    eta = None
    if total and done == total:
        eta = 0
    elif total and rate > 0 and done < total:
        eta = (total - done) / rate
    parts.append(f"Phase ETA {duration(eta)}")
    return " | ".join(parts)


class Progress:
    """One periodic reporter continues even when a read or a SQLite task blocks."""

    def __init__(self, interval=10):
        self.interval = interval
        self.stop = threading.Event()
        self.lock = threading.Lock()
        self.thread = threading.Thread(target=self._watch, daemon=True)
        self.name = None

    def __enter__(self):
        self.start = self.sample_time = time.monotonic()
        self.previous = snapshot()[0]
        self.thread.start()
        return self

    def __exit__(self, *exc):
        self.stop.set()
        self.thread.join()

    def begin(self, name, total=None, unit="", offset=0):
        with self.lock:
            self.name, self.unit, self.total = name, unit, total
            self.done = self.last_done = self.offset = offset
            self.phase_start = self.last_time = time.monotonic()
            print(f"[{duration(int(self.phase_start - self.start))}] {name}", flush=True)

    def update(self, done):
        with self.lock:
            self.done = done
            if self.total and done == self.total:
                print(self._line(time.monotonic(), final=True), flush=True)

    def _line(self, now, final=False):
        recent = None
        if not final and self.unit == "bytes" and now > self.last_time:
            recent = (self.done - self.last_done) / (now - self.last_time)
        self.last_time, self.last_done = now, self.done
        text = status(
            self.name,
            self.unit,
            self.done,
            self.total,
            self.offset,
            now - self.phase_start,
            recent,
        )
        return f"[{duration(int(now - self.start))}] {text}"

    def _watch(self):
        while not self.stop.wait(self.interval):
            current = snapshot()
            with self.lock:
                now = time.monotonic()
                usage = metrics(self.previous, current, now - self.sample_time)
                self.previous, self.sample_time = current[0], now
                if self.name:
                    print(f"{self._line(now)} | {usage}", flush=True)
