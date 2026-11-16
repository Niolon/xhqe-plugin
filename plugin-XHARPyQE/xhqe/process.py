"""Run an external program while streaming its log.

Output goes to a log file, which is polled so that a GUI can stay responsive
(`on_output`) and cancel the run (`should_stop`).
"""
from __future__ import annotations

import os
import subprocess
import sys
import time
from typing import Callable, Dict, Optional, Sequence


class Cancelled(RuntimeError):
  pass


class ProcessFailed(RuntimeError):
  def __init__(self, cmd: Sequence[str], returncode: int, log_path: str):
    self.returncode = returncode
    self.log_path = log_path
    super().__init__("%s exited with status %d; see %s"
                     % (os.path.basename(cmd[0]), returncode, log_path))


def run(cmd: Sequence[str], cwd: str, log_path: str,
        env: Optional[Dict[str, str]] = None,
        on_output: Optional[Callable[[str], None]] = None,
        should_stop: Optional[Callable[[], bool]] = None,
        poll_interval: float = 0.5) -> None:
  """Run `cmd` in `cwd`; raise ProcessFailed on a nonzero exit, Cancelled on request."""
  full_env = dict(os.environ)
  if env:
    full_env.update(env)
  flags = getattr(subprocess, "CREATE_NO_WINDOW", 0) if sys.platform == "win32" else 0
  with open(log_path, "wb") as log_out, open(log_path, "rb") as log_in:
    proc = subprocess.Popen(list(cmd), cwd=cwd, env=full_env, stdout=log_out,
                            stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                            creationflags=flags)

    def drain():
      chunk = log_in.read()
      if chunk and on_output:
        on_output(chunk.decode("utf-8", errors="replace"))

    try:
      while proc.poll() is None:
        drain()
        if should_stop and should_stop():
          proc.terminate()
          proc.wait()
          raise Cancelled("%s was stopped" % os.path.basename(cmd[0]))
        time.sleep(poll_interval)
      drain()
    except BaseException:
      if proc.poll() is None:
        proc.kill()
      raise
  if proc.returncode != 0:
    raise ProcessFailed(cmd, proc.returncode, log_path)
