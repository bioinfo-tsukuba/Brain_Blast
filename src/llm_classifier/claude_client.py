"""Adapter around the `claude` CLI (`claude -p`). The optimizer only sees `complete()`."""

import shutil
import subprocess
import tempfile
import time


SYSTEM_PROMPT = (
    "You are an expert prompt engineer optimizing a classification prompt that another "
    "language model will execute. Answer only in the requested tagged format."
)


class ClaudeCLI:
    def __init__(self, model: str | None = None, timeout: int = 900, executable: str = "claude"):
        self.executable = shutil.which(executable) or executable
        self.model = model
        self.timeout = timeout

    @property
    def params(self) -> dict:
        return {"client": "claude-cli", "model": self.model or "(CLI default)"}

    def complete(self, prompt: str, attempts: int = 4) -> str:
        """Retry transient CLI failures / timeouts with a growing pause."""
        for i in range(1, attempts + 1):
            try:
                return self._complete(prompt)
            except (RuntimeError, subprocess.TimeoutExpired) as e:
                if i == attempts:
                    raise
                print(f"claude CLI attempt {i} failed ({str(e)[:200]}); retrying", flush=True)
                time.sleep(60 * i)

    def _complete(self, prompt: str) -> str:
        cmd = [
            self.executable, "-p",
            "--output-format", "text",
            "--tools", "",
            "--setting-sources", "",
            "--no-session-persistence",
            "--system-prompt", SYSTEM_PROMPT,
        ]
        if self.model:
            cmd += ["--model", self.model]
        # Run from an empty temp dir so the CLI cannot pick up this repo's CLAUDE.md or data.
        with tempfile.TemporaryDirectory() as tmp:
            proc = subprocess.run(cmd, input=prompt, capture_output=True, text=True,
                                  timeout=self.timeout, cwd=tmp)
        if proc.returncode != 0:
            raise RuntimeError(f"claude CLI failed ({proc.returncode}): {proc.stderr[-2000:]}")
        return proc.stdout
