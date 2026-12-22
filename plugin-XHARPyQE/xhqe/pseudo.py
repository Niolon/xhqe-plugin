"""A per-user cache of pseudopotentials made by the bundled generators.

NC datasets come from xharpy-oncvpsp.x (SPMS recipes), USPP and PAW from
xharpy-pslibrary.x. Each element/functional/family is generated once in a
scratch folder; the .UPF, its .xae reconstruction companion and, for NC, the
ONCV log (which holds the cutoff convergence tables) are kept. NC and USPP
runs need the .xae for the matched all-electron reconstruction; PAW embeds
its own.
"""
from __future__ import annotations

import math
import os
import re
import shutil
import tempfile
from typing import Callable, Dict, Iterable, Optional, Tuple

from . import process

QUALITY = "recommended"
NC_ENERGY_ERROR = 1e-4   # Ha per electron for the NC cutoff hint (PseudoDojo "normal")


class PseudoError(RuntimeError):
  pass


def _oncv_cutoff(log_path: str) -> float:
  """ecutwfc (Ry) reaching NC_ENERGY_ERROR in every channel of an ONCV log."""
  with open(log_path, encoding="utf-8", errors="replace") as f:
    text = f.read()
  worst = 0.0
  for table in re.findall(r"Energy error per electron\s+Cutoff\s*\n.*\n((?:[ \t]*[0-9.]+[ \t]+[0-9.]+[ \t]+[0-9.]+[ \t]*\n)+)",
                          text):
    for line in table.strip().splitlines():
      error_ha, _, cutoff_ha = (float(v) for v in line.split())
      if abs(error_ha - NC_ENERGY_ERROR) < 1e-12:
        worst = max(worst, cutoff_ha)
  if worst == 0.0:
    raise PseudoError("No convergence table in %s." % os.path.basename(log_path))
  return 2.0 * worst


def suggested_cutoffs(upf_path: str) -> Tuple[float, float]:
  """(ecutwfc, ecutrho) in Ry suggested by the dataset itself."""
  oncv_log = upf_path[:-4] + ".oncv.log"
  if os.path.isfile(oncv_log):
    wfc = _oncv_cutoff(oncv_log)
    return wfc, 4.0 * wfc
  with open(upf_path, encoding="utf-8", errors="replace") as f:
    head = f.read(1 << 16)
  wfc = re.search(r'wfc_cutoff\s*=\s*"\s*([0-9.eEdD+-]+)', head)
  rho = re.search(r'rho_cutoff\s*=\s*"\s*([0-9.eEdD+-]+)', head)
  if not (wfc and rho):
    wfc = re.search(r"Suggested minimum cutoff for wavefunctions:\s*([0-9.]+)", head)
    rho = re.search(r"Suggested minimum cutoff for charge density:\s*([0-9.]+)", head)
  if not (wfc and rho):
    raise PseudoError("%s states no suggested cutoffs." % os.path.basename(upf_path))
  return tuple(float(m.group(1).replace("d", "e").replace("D", "e")) for m in (wfc, rho))


def z_valence(upf_path: str) -> float:
  """Valence charge of a dataset (UPF v2 attribute, or the UPF v1 header line)."""
  with open(upf_path, encoding="utf-8", errors="replace") as f:
    head = f.read(1 << 16)
  m = (re.search(r'z_valence\s*=\s*"\s*([0-9.eEdD+-]+)', head)
       or re.search(r"([0-9.eEdD+-]+)\s+Z valence", head))
  if not m:
    raise PseudoError("%s states no valence charge." % os.path.basename(upf_path))
  return float(m.group(1).replace("d", "e").replace("D", "e"))


def recommended_cutoffs(upf_paths: Iterable[str]) -> Tuple[float, float]:
  """The largest suggestion over all datasets, rounded up to whole Ry."""
  pairs = [suggested_cutoffs(p) for p in upf_paths]
  return (float(math.ceil(max(p[0] for p in pairs))),
          float(math.ceil(max(p[1] for p in pairs))))


class PseudoLibrary:
  def __init__(self, root: str, generators: Dict[str, str]):
    """`generators` maps family ('nc', 'uspp', 'paw') to its generator executable."""
    self.root = root
    self.generators = generators

  def _prefix(self, element: str, functional: str, family: str) -> str:
    return "%s.%s.%s.%s" % (element, functional, family, QUALITY)

  def path(self, element: str, functional: str, family: str) -> str:
    return os.path.join(self.root, functional, family,
                        self._prefix(element, functional, family) + ".UPF")

  def companion(self, element: str, functional: str, family: str) -> str:
    return self.path(element, functional, family)[:-4] + ".xae"

  def missing(self, elements: Iterable[str], functional: str, family: str):
    return [e for e in elements if not os.path.isfile(self.path(e, functional, family))]

  def ensure(self, elements: Iterable[str], functional: str, family: str,
             on_output: Optional[Callable[[str], None]] = None,
             should_stop: Optional[Callable[[], bool]] = None) -> Dict[str, str]:
    """Element -> UPF path, generating whatever is not cached yet."""
    elements = list(elements)
    for element in self.missing(elements, functional, family):
      if on_output:
        on_output("Generating %s %s dataset for %s ...\n"
                  % (functional.upper(), family.upper(), element))
      self._generate(element, functional, family, should_stop)
    return {e: self.path(e, functional, family) for e in elements}

  def _generate(self, element: str, functional: str, family: str,
                should_stop: Optional[Callable[[], bool]]) -> None:
    target = os.path.dirname(self.path(element, functional, family))
    os.makedirs(target, exist_ok=True)
    prefix = self._prefix(element, functional, family)
    scratch = tempfile.mkdtemp(prefix="gen-%s-" % element, dir=target)
    try:
      with open(os.path.join(scratch, "pseudo.in"), "w") as f:
        f.write("&pseudo\n  element = '%s'\n  functional = '%s'\n  family = '%s'\n"
                "  quality = '%s'\n  prefix = '%s'\n/\n"
                % (element, functional, family, QUALITY, prefix))
      log = os.path.join(scratch, "generator.log")
      try:
        process.run([self.generators[family], "-in", "pseudo.in"], cwd=scratch, log_path=log,
                    env={"OMP_NUM_THREADS": "1"}, should_stop=should_stop)
      except process.ProcessFailed:
        kept = os.path.join(target, prefix + ".failed.log")
        shutil.copyfile(log, kept)
        raise PseudoError("Generating the %s %s dataset for %s failed; see %s"
                          % (functional.upper(), family.upper(), element, kept))
      if not os.path.isfile(os.path.join(scratch, prefix + ".xae")):
        raise PseudoError("The generator did not finish %s (no .xae companion)." % prefix)
      keep = (".oncv.log", ".xae", ".UPF") if family == "nc" else (".xae", ".UPF")
      for ext in keep:  # the UPF last: its presence marks a complete entry
        os.replace(os.path.join(scratch, prefix + ext), os.path.join(target, prefix + ext))
    finally:
      shutil.rmtree(scratch, ignore_errors=True)
