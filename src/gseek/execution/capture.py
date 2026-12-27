"""Bounded subprocess output capture and stdin feeding helpers."""

from __future__ import annotations

import subprocess
import threading
from collections import deque
from contextlib import suppress
from typing import Any

_CAPTURE_CHUNK = 8192
_JOIN_TIMEOUT_S = 5.0


class _BoundedCapture:
    """Drain stdout/stderr pipes without allowing unbounded memory growth."""

    def __init__(
        self, process: subprocess.Popen[str], stdout_limit: int, stderr_limit: int
    ) -> None:
        self.process = process
        self.stdout_limit = max(0, stdout_limit)
        self.stderr_limit = max(0, stderr_limit)
        self.stdout_parts: list[str] = []
        self.stdout_size = 0
        self.stdout_truncated = False
        self.stderr_parts: deque[str] = deque()
        self.stderr_size = 0
        self.stderr_truncated = False
        self._threads: list[threading.Thread] = []

    def start(self) -> None:
        if self.process.stdout is not None:
            thread = threading.Thread(target=self._read_stdout, daemon=True)
            thread.start()
            self._threads.append(thread)
        if self.process.stderr is not None:
            thread = threading.Thread(target=self._read_stderr, daemon=True)
            thread.start()
            self._threads.append(thread)

    def _read_stdout(self) -> None:
        assert self.process.stdout is not None
        try:
            while chunk := self.process.stdout.read(_CAPTURE_CHUNK):
                remaining = self.stdout_limit - self.stdout_size
                if remaining > 0:
                    self.stdout_parts.append(chunk[:remaining])
                    self.stdout_size += min(len(chunk), remaining)
                if len(chunk) > max(0, remaining):
                    self.stdout_truncated = True
        except (OSError, ValueError):  # pragma: no cover - closed pipe
            pass

    def _read_stderr(self) -> None:
        assert self.process.stderr is not None
        try:
            while chunk := self.process.stderr.read(_CAPTURE_CHUNK):
                self.stderr_parts.append(chunk)
                self.stderr_size += len(chunk)
                while self.stderr_size > self.stderr_limit and self.stderr_parts:
                    removed = self.stderr_parts.popleft()
                    self.stderr_size -= len(removed)
                    self.stderr_truncated = True
        except (OSError, ValueError):  # pragma: no cover - closed pipe
            pass

    def join(self) -> None:
        for thread in self._threads:
            thread.join(timeout=_JOIN_TIMEOUT_S)
        self._close_stream(self.process.stdout)
        self._close_stream(self.process.stderr)

    @staticmethod
    def _close_stream(stream: Any) -> None:
        if stream is not None:
            with suppress(OSError):
                stream.close()

    @property
    def stdout(self) -> str:
        return "".join(self.stdout_parts)

    @property
    def stderr(self) -> str:
        return "".join(self.stderr_parts)


class _StdinWriter:
    """Feed ``stdin_text`` without blocking the main execution path."""

    def __init__(self, stream: Any, text: str) -> None:
        self.stream = stream
        self.text = text
        self._thread = threading.Thread(target=self._write, daemon=True)

    def start(self) -> None:
        self._thread.start()

    def _write(self) -> None:
        try:
            self.stream.write(self.text)
            self.stream.flush()
        except (BrokenPipeError, OSError, ValueError):
            pass
        finally:
            with suppress(OSError):
                self.stream.close()

    def join(self) -> None:
        self._thread.join(timeout=_JOIN_TIMEOUT_S)
