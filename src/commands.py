                  

import shlex
import subprocess
from pathlib import Path
from typing import IO, Iterable, Optional, Union

from loguru import logger


PathLike = Union[str, Path]


def command_prefix(command: PathLike):
    """Return an executable prefix while preserving existing paths containing spaces."""
    value = str(command)
    expanded_path = Path(value).expanduser()
    if expanded_path.exists():
        return [str(expanded_path)]
    prefix = shlex.split(value)
    if not prefix:
        raise ValueError("Command must not be empty")
    return prefix


def run_command(
    command: Iterable[PathLike],
    *,
    capture_output: bool = False,
    cwd: Optional[PathLike] = None,
    stdout: Optional[IO[str]] = None,
) -> subprocess.CompletedProcess:
    # Optimization: execute argument lists and check exit codes to avoid shell interpolation and silent failures.
    arguments = [str(value) for value in command]
    logger.info("{}", subprocess.list2cmdline(arguments))
    return subprocess.run(
        arguments,
        check=True,
        text=True,
        capture_output=capture_output,
        cwd=str(cwd) if cwd is not None else None,
        stdout=stdout,
    )
