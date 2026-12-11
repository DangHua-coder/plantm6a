"""External command execution helpers for orthology workflows."""

import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path


class ExternalToolError(RuntimeError):
    """Raised when an external executable cannot be used successfully."""


@dataclass
class CommandResult:
    command: list
    returncode: int
    stdout: str
    stderr: str


def resolve_executable(value, default_name=None):
    name = str(value or default_name or "")
    if not name:
        raise ExternalToolError("executable name is empty")
    candidate = Path(name).expanduser()
    if candidate.parent != Path(".") or candidate.is_absolute():
        if not candidate.is_file():
            raise ExternalToolError("executable not found: {}".format(candidate))
        return str(candidate.resolve())
    resolved = shutil.which(name)
    if not resolved:
        raise ExternalToolError("executable not found on PATH: {}".format(name))
    return resolved


def run_command(command, cwd=None, log_prefix=None, runner=None):
    if runner is None:
        completed = subprocess.run(
            [str(value) for value in command],
            cwd=str(cwd) if cwd else None,
            text=True,
            capture_output=True,
        )
        result = CommandResult(list(map(str, command)), completed.returncode, completed.stdout, completed.stderr)
    else:
        result = runner([str(value) for value in command], cwd=Path(cwd) if cwd else None)
        if isinstance(result, subprocess.CompletedProcess):
            result = CommandResult(list(map(str, command)), result.returncode, result.stdout or "", result.stderr or "")
    if log_prefix:
        prefix = Path(log_prefix)
        prefix.parent.mkdir(parents=True, exist_ok=True)
        prefix.with_suffix(".stdout.txt").write_text(result.stdout or "")
        prefix.with_suffix(".stderr.txt").write_text(result.stderr or "")
        prefix.with_suffix(".command.txt").write_text(" ".join(result.command) + "\n")
    if result.returncode != 0:
        raise ExternalToolError("command failed with exit {}: {}\n{}".format(result.returncode, " ".join(result.command), result.stderr.strip()))
    return result
