"""Stage timings and honest progress, including opaque VTK operations."""
from contextlib import contextmanager
from threading import Event, Thread
from time import perf_counter

class Progress:
    def __init__(self, name, total=None):
        self.name, self.total, self.done = name, total, 0
        self.start = perf_counter()
        self.stop = Event()

    def report(self, state):
        elapsed = perf_counter() - self.start
        line = f"[mesh] {self.name} | {state} | elapsed {elapsed:.1f}s"
        if self.total and self.done:
            rate = self.done / max(elapsed, 1e-9)
            line += f" | {self.done:,}/{self.total:,} ({100*self.done/self.total:.1f}%) | {rate:,.0f}/s | ETA {(self.total-self.done)/rate:.1f}s"
        else:
            line += " | progress/ETA not yet measurable"
        print(line, flush=True)

    def heartbeat(self):
        while not self.stop.wait(5):
            self.report("working")

    def __enter__(self):
        self.report("start")
        self.thread = Thread(target=self.heartbeat, daemon=True)
        self.thread.start()
        return self

    def __exit__(self, typ, value, tb):
        self.stop.set()
        self.thread.join()
        if typ is None and self.total is not None:
            self.done = self.total
        self.report("done" if typ is None else "FAILED")

def stage(name, fn, *args, **kwargs):
    with Progress(name):
        return fn(*args, **kwargs)
