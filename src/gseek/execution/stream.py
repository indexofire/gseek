"""Streaming subprocess handle for line-by-line command output."""

from __future__ import annotations

import subprocess
import threading
import time
from collections import deque
from collections.abc import Iterator
from contextlib import suppress

from gseek.errors import ExecutionError

from .capture import _CAPTURE_CHUNK
from .command import CommandPlan, ProcessResult

# Grace period between stdout EOF and SIGKILL: a tool may close its output
# pipe while still finalizing side files.
_CLOSE_GRACE_S = 10.0


def _kill_process(process: subprocess.Popen[str]) -> None:
    from .executor import Executor

    Executor._kill(process)


class StreamedProcess:
    """A running command whose stdout is consumed incrementally."""

    def __init__(
        self,
        *,
        plan: CommandPlan,
        process: subprocess.Popen[str],
        started: float,
        stderr_limit: int = 64_000,
        stdout_line_limit: int = 8_000_000,
    ) -> None:
        self.plan = plan
        self.process = process
        self.started = started
        self.stderr_limit = stderr_limit
        self.stdout_line_limit = stdout_line_limit
        self._stderr_chunks: deque[str] = deque()
        self._stderr_size = 0
        self.stderr_truncated = False
        self._stderr_thread = threading.Thread(target=self._drain_stderr, daemon=True)
        self._timer: threading.Timer | None = None
        self._timed_out = False
        self._closed = False
        self._started = False
        self.returncode: int | None = None
        self.stderr = ""

    def start(self) -> None:
        self._started = True
        self._stderr_thread.start()
        if self.plan.timeout_s is not None:

            def on_timeout() -> None:
                self._timed_out = True
                _kill_process(self.process)

            self._timer = threading.Timer(self.plan.timeout_s, on_timeout)
            self._timer.daemon = True
            self._timer.start()

    def _drain_stderr(self) -> None:
        if self.process.stderr is None:
            return
        try:
            while chunk := self.process.stderr.read(_CAPTURE_CHUNK):
                self._stderr_chunks.append(chunk)
                self._stderr_size += len(chunk)
                while self._stderr_size > self.stderr_limit and self._stderr_chunks:
                    removed = self._stderr_chunks.popleft()
                    self._stderr_size -= len(removed)
                    self.stderr_truncated = True
        except (OSError, ValueError):  # pragma: no cover - closed pipe
            pass

    def iter_lines(self) -> Iterator[str]:
        """Yield stdout lines (without trailing newline)."""
        if self.process.stdout is None:
            return
        for line in self.process.stdout:
            if len(line) > self.stdout_line_limit:
                raise ExecutionError(
                    f"stdout line exceeds {self.stdout_line_limit} characters: {self.plan.argv[0]}",
                    argv=self.plan.argv,
                )
            yield line.rstrip("\n")

    def wait(self) -> ProcessResult:
        """Reap the process and return its result, raising on failure."""
        if not self._closed:
            self.close()
        duration = time.monotonic() - self.started
        result = ProcessResult(
            plan=self.plan,
            returncode=self.returncode if self.returncode is not None else -1,
            stdout="",
            stderr=self.stderr,
            duration_s=duration,
            timed_out=self._timed_out,
            stderr_path=self.plan.stderr,
            stderr_truncated=self.stderr_truncated,
        )
        if self._timed_out:
            raise ExecutionError(
                f"command timed out after {self.plan.timeout_s}s: {self.plan.argv[0]}",
                argv=self.plan.argv,
                returncode=result.returncode,
                stderr=result.stderr_tail,
                timed_out=True,
            )
        if result.returncode not in self.plan.expected_codes:
            raise ExecutionError(
                f"command failed with exit code {result.returncode}: {self.plan.argv[0]}",
                argv=self.plan.argv,
                returncode=result.returncode,
                stderr=result.stderr_tail,
            )
        return result

    def close(self) -> None:
        if self._closed:
            return
        self._closed = True
        if self._timer is not None:
            self._timer.cancel()
        if self.process.stdout is not None:
            with suppress(OSError):  # pragma: no cover - defensive
                self.process.stdout.close()
        if self.process.poll() is None:
            # Stdout reached EOF but the child may still be finalizing (aux
            # files, fsync). Give it a grace period before killing so a clean
            # run is not reported as exit code -9. A pre-start failure has no
            # consumer at all: kill immediately.
            if self._started:
                try:
                    self.process.wait(timeout=_CLOSE_GRACE_S)
                except subprocess.TimeoutExpired:
                    _kill_process(self.process)
            else:
                _kill_process(self.process)
        self.returncode = self.process.wait()
        # The drain thread may never have started when close() runs from a
        # pre-start failure path; joining an unstarted thread would raise.
        if self._stderr_thread.is_alive():
            self._stderr_thread.join(timeout=5)
        self.stderr = "".join(self._stderr_chunks)
        if self.plan.stderr is not None:
            # Diagnostics only: an unwritable stderr path must not mask the
            # original failure (the in-memory copy is still returned).
            with suppress(OSError):
                self.plan.stderr.parent.mkdir(parents=True, exist_ok=True)
                self.plan.stderr.write_text(self.stderr, encoding="utf-8")

    def __enter__(self) -> StreamedProcess:
        return self

    def __exit__(self, *args: object) -> None:
        self.close()
