"""Locate, download and unpack XHARPy-QE release packages.

A release package unpacks to a single folder
`xharpy-qe-<version>-<commit>-<platform>/` with `bin/`, `docs/` and
`licenses/`. Packages are kept side by side under an install root; the file
`current.txt` names the active one.
"""
from __future__ import annotations

import hashlib
import json
import os
import platform
import shutil
import sys
import tarfile
import tempfile
import urllib.request
import zipfile
from dataclasses import dataclass
from typing import Callable, Optional, Tuple

EXECUTABLES = ("xharpy-qe.x", "xharpy-pslibrary.x", "xharpy-oncvpsp.x")
CURRENT_FILE = "current.txt"
USER_AGENT = "XHARPyQE-Olex2-plugin"


class InstallError(RuntimeError):
  pass


@dataclass(frozen=True)
class Toolchain:
  root: str        # the unpacked package folder
  qe: str
  pslibrary: str
  oncvpsp: str

  @property
  def name(self) -> str:
    return os.path.basename(self.root.rstrip("/\\"))

  @property
  def docs(self) -> str:
    return os.path.join(self.root, "docs")


def platform_tag() -> Optional[str]:
  machine = platform.machine().lower()
  if machine not in ("amd64", "x86_64"):
    return None
  if sys.platform == "win32":
    return "windows-x86_64"
  if sys.platform.startswith("linux"):
    return "linux-x86_64"
  return None


def _exe(bin_dir: str, name: str) -> str:
  return os.path.join(bin_dir, name + (".exe" if sys.platform == "win32" else ""))


def toolchain_at(package_dir: str) -> Optional[Toolchain]:
  """The toolchain in an unpacked package folder (or its bin/ folder), if complete."""
  package_dir = os.path.abspath(package_dir)
  if os.path.basename(package_dir) == "bin":
    package_dir = os.path.dirname(package_dir)
  paths = [_exe(os.path.join(package_dir, "bin"), n) for n in EXECUTABLES]
  if not all(os.path.isfile(p) for p in paths):
    return None
  return Toolchain(package_dir, *paths)


def find_toolchain(install_root: str, override: str = "") -> Optional[Toolchain]:
  """An explicit package path wins; otherwise the active package under install_root."""
  if override:
    return toolchain_at(override)
  current = os.path.join(install_root, CURRENT_FILE)
  if os.path.isfile(current):
    with open(current, encoding="utf-8") as f:
      name = f.read().strip()
    if name:
      found = toolchain_at(os.path.join(install_root, name))
      if found:
        return found
  return None


_SUPPORT_CACHE = {}


def supports(executable: str, option: str) -> bool:
  """True when `executable` knows the input option `option`.

  Releases share a version number, so features are detected instead: gfortran
  keeps every namelist object name as a string in the executable. Cached per
  file size and modification time.
  """
  try:
    st = os.stat(executable)
  except OSError:
    return False
  key = (os.path.abspath(executable), st.st_size, st.st_mtime, option)
  if key not in _SUPPORT_CACHE:
    needle = option.encode("ascii")
    found, tail = False, b""
    with open(executable, "rb") as f:
      for block in iter(lambda: f.read(1 << 22), b""):
        if needle in tail + block:
          found = True
          break
        tail = block[-len(needle):]
    _SUPPORT_CACHE[key] = found
  return _SUPPORT_CACHE[key]


def sha256_of(path: str) -> str:
  h = hashlib.sha256()
  with open(path, "rb") as f:
    for block in iter(lambda: f.read(1 << 20), b""):
      h.update(block)
  return h.hexdigest()


def _open(url: str):
  return urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": USER_AGENT}),
                                timeout=60)


def latest_release_asset(repo: str, tag: str = "latest") -> Tuple[str, str, Optional[str]]:
  """(asset name, download URL, sha256 or None) of this platform's package in a GitHub release."""
  plat = platform_tag()
  if plat is None:
    raise InstallError("No XHARPy-QE package exists for %s/%s." % (sys.platform, platform.machine()))
  api = "https://api.github.com/repos/%s/releases/%s" % (
    repo, "latest" if tag == "latest" else "tags/" + tag)
  try:
    with _open(api) as r:
      release = json.load(r)
  except Exception as e:
    raise InstallError("Could not read release %s of %s: %s" % (tag, repo, e))
  assets = {a["name"]: a["browser_download_url"] for a in release.get("assets", [])}
  matches = [n for n in assets if plat in n and n.endswith((".zip", ".tar.gz", ".tar.xz"))]
  if not matches:
    raise InstallError("Release %s of %s has no %s package." % (release.get("tag_name"), repo, plat))
  name = sorted(matches)[0]
  digest = None
  if "SHA256SUMS" in assets:
    with _open(assets["SHA256SUMS"]) as r:
      for line in r.read().decode().splitlines():
        parts = line.split()
        if len(parts) == 2 and parts[1].lstrip("*") == name:
          digest = parts[0].lower()
  return name, assets[name], digest


def download(url: str, dest: str, on_progress: Optional[Callable[[int, int], None]] = None) -> None:
  with _open(url) as r, open(dest, "wb") as out:
    total = int(r.headers.get("Content-Length") or 0)
    done = 0
    for block in iter(lambda: r.read(1 << 20), b""):
      out.write(block)
      done += len(block)
      if on_progress:
        on_progress(done, total)


def _safe_members(names, target: str):
  root = os.path.realpath(target)
  for name in names:
    path = os.path.realpath(os.path.join(target, name))
    if path != root and not path.startswith(root + os.sep):
      raise InstallError("Archive entry escapes the install folder: " + name)


def unpack(archive: str, install_root: str, expected_sha256: Optional[str] = None) -> Toolchain:
  """Verify and unpack a release package, then make it the active one."""
  if expected_sha256 and sha256_of(archive) != expected_sha256.lower():
    raise InstallError("Checksum mismatch for " + os.path.basename(archive))
  os.makedirs(install_root, exist_ok=True)
  staging = tempfile.mkdtemp(prefix=".unpack-", dir=install_root)
  try:
    if archive.endswith(".zip"):
      with zipfile.ZipFile(archive) as z:
        _safe_members(z.namelist(), staging)
        z.extractall(staging)
    else:
      with tarfile.open(archive) as t:
        _safe_members(t.getnames(), staging)
        t.extractall(staging)
    tops = [d for d in os.listdir(staging) if os.path.isdir(os.path.join(staging, d))]
    if len(tops) != 1 or toolchain_at(os.path.join(staging, tops[0])) is None:
      raise InstallError(os.path.basename(archive) + " is not an XHARPy-QE release package.")
    final = os.path.join(install_root, tops[0])
    if os.path.exists(final):
      shutil.rmtree(final)
    os.replace(os.path.join(staging, tops[0]), final)
  finally:
    shutil.rmtree(staging, ignore_errors=True)
  if sys.platform != "win32":
    for name in EXECUTABLES:
      os.chmod(_exe(os.path.join(final, "bin"), name), 0o755)
  return activate(install_root, final)


def activate(install_root: str, package_dir: str) -> Toolchain:
  found = toolchain_at(package_dir)
  if found is None:
    raise InstallError("No XHARPy-QE executables in " + package_dir)
  if os.path.dirname(found.root) == os.path.abspath(install_root):
    with open(os.path.join(install_root, CURRENT_FILE), "w", encoding="utf-8") as f:
      f.write(found.name + "\n")
  return found


def install_latest(repo: str, install_root: str,
                   on_progress: Optional[Callable[[int, int], None]] = None,
                   tag: str = "latest") -> Toolchain:
  name, url, digest = latest_release_asset(repo, tag)
  os.makedirs(install_root, exist_ok=True)
  archive = os.path.join(install_root, name)
  try:
    download(url, archive, on_progress)
    return unpack(archive, install_root, digest)
  finally:
    if os.path.exists(archive):
      os.remove(archive)
