"""A per-user cache of pseudopotentials made by the bundled generators.

NC datasets come from xharpy-oncvpsp.x (SPMS recipes), USPP and PAW from
xharpy-pslibrary.x. Each element/functional/family is generated once in a
scratch folder; the .UPF, its .xae reconstruction companion, a .recipe file
naming the recipe used and, for NC, the ONCV log (which holds the cutoff
convergence tables) are kept. NC and USPP runs need the .xae for the matched
all-electron reconstruction; PAW embeds its own.

USPP and PAW come in PSLibrary quality tiers: 'recommended' (the PSLibrary
author's choice per element), 'high' (more semicore states in the valence,
smaller radii, higher cutoffs) and 'low' (softer, fewer semicore states). A tier
without a recipe for an element falls back to the recommended one; where a tier
holds several, the one with the most (high) or fewest (low) semicore shells,
then the newest, is taken. SPMS has one NC recipe per element.
"""
from __future__ import annotations

import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from typing import Callable, Dict, Iterable, List, Optional, Tuple

from . import process

RECOMMENDED = "recommended"
QUALITIES = (RECOMMENDED, "high", "low")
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


# What quality 'high' (GUI: Explicit electrons: More) adds to the valence over the recommended PSLibrary
# recipe (PSLibrary pinned by XHARPy-QE 0.2.1); elements not listed differ at
# most in version or construction details.
HIGH_ADDS = dict(
  [(e, "3s3p") for e in ("Fe", "Ni", "Cu", "Zn")]
  + [(e, "4s4p") for e in ("Pd", "Ag", "Cd")]
  + [("Hg", "5s5p"), ("Ir", "5s5p and 4f"), ("Pt", "5s5p and 4f")]
  + [(e, "4f") for e in ("Hf", "Ta", "W", "Re", "Os", "Au")]
  + [(e, "4f") for e in ("Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er",
                         "Tm", "Yb", "Lu")]
  + [(e, "3d") for e in ("Ge", "As", "Se", "Br")]
  + [(e, "4d") for e in ("Sb", "Te", "I")])


# How the GUI names the tiers in messages.
TIER_NAMES = {"recommended": "Standard", "high": "More", "low": "Fewer"}


def quality_note(element: str) -> str:
  """One line on what Explicit electrons: More changes for an element; '' if nothing."""
  adds = HIGH_ADDS.get(element)
  if not adds:
    return ""
  return ("Ultrasoft/PAW: Explicit electrons 'More' also calculates the %s shell%s"
          % (adds, "s" if " and " in adds else ""))


def effective_quality(family: str, quality: str) -> str:
  """The tier that applies: NC has only one."""
  return RECOMMENDED if family == "nc" else quality


def parse_catalogue(text: str) -> Dict[Tuple[str, str, str], List[str]]:
  """`xharpy-pslibrary.x --list` -> {(element, family, quality): [recipe, ...]}."""
  found: Dict[Tuple[str, str, str], List[str]] = {}
  for line in text.splitlines():
    parts = line.split()
    if len(parts) >= 4 and parts[1] in ("uspp", "paw") and parts[2] in QUALITIES:
      found.setdefault((parts[0], parts[1], parts[2]), []).append(parts[3])
  return found


def semicore_shells(recipe: str) -> int:
  """Shells beyond the minimal valence in a PSLibrary label: 'Fe-spn-...' -> 2."""
  parts = recipe.split("-")
  return sum(parts[1].count(c) for c in "spdf") if len(parts) > 2 else 0


def _version(recipe: str) -> Tuple[int, ...]:
  m = re.search(r"_psl\.([0-9.]+)$", recipe)
  return tuple(int(x) for x in m.group(1).split(".") if x) if m else ()


def choose_recipe(candidates: Iterable[str], quality: str) -> str:
  """The candidate of a tier: most semicore for high, fewest for low; then newest."""
  sign = 1 if quality == "high" else -1
  return max(candidates, key=lambda r: (sign * semicore_shells(r), _version(r)))


def _recipe_from_log(text: str) -> str:
  """The recipe a generator run used, from its log ('' if not stated)."""
  m = (re.search(r"^Recipe source:.*:\s*(\S+)\s*$", text, re.M)
       or re.search(r"^Recipe:\s*(\S+)", text, re.M))
  return m.group(1) if m else ""


class PseudoLibrary:
  def __init__(self, root: str, generators: Dict[str, str]):
    """`generators` maps family ('nc', 'uspp', 'paw') to its generator executable."""
    self.root = root
    self.generators = generators
    self._catalogue: Optional[Dict[Tuple[str, str, str], List[str]]] = None

  def _prefix(self, element: str, functional: str, family: str, quality: str) -> str:
    return "%s.%s.%s.%s" % (element, functional, family, effective_quality(family, quality))

  def path(self, element: str, functional: str, family: str, quality: str = RECOMMENDED) -> str:
    return os.path.join(self.root, functional, family,
                        self._prefix(element, functional, family, quality) + ".UPF")

  def companion(self, element: str, functional: str, family: str,
                quality: str = RECOMMENDED) -> str:
    return self.path(element, functional, family, quality)[:-4] + ".xae"

  def recipe(self, element: str, functional: str, family: str, quality: str = RECOMMENDED) -> str:
    """The recipe a cached dataset was made from; '' if not recorded."""
    try:
      with open(self.path(element, functional, family, quality)[:-4] + ".recipe") as f:
        return f.read().strip()
    except OSError:
      return ""

  def missing(self, elements: Iterable[str], functional: str, family: str,
              quality: str = RECOMMENDED):
    return [e for e in elements if not os.path.isfile(self.path(e, functional, family, quality))]

  def ensure(self, elements: Iterable[str], functional: str, family: str,
             on_output: Optional[Callable[[str], None]] = None,
             should_stop: Optional[Callable[[], bool]] = None,
             quality: str = RECOMMENDED) -> Dict[str, str]:
    """Element -> UPF path, generating whatever is not cached yet."""
    elements = list(elements)
    quality = effective_quality(family, quality)
    for element in self.missing(elements, functional, family, quality):
      if on_output:
        on_output("Generating %s %s%s dataset for %s ...\n"
                  % (functional.upper(), family.upper(),
                     "" if quality == RECOMMENDED
                     else " (explicit electrons: %s)" % TIER_NAMES.get(quality, quality), element))
      self._generate(element, functional, family, quality, should_stop, on_output)
    return {e: self.path(e, functional, family, quality) for e in elements}

  def tier_recipe(self, element: str, family: str, quality: str) -> str:
    """The explicit recipe for a non-recommended tier; '' = use the recommended one."""
    if effective_quality(family, quality) == RECOMMENDED:
      return ""
    if self._catalogue is None:
      flags = getattr(subprocess, "CREATE_NO_WINDOW", 0) if sys.platform == "win32" else 0
      try:
        out = subprocess.run([self.generators[family], "--list"], stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                             env=dict(os.environ, OMP_NUM_THREADS="1"),
                             timeout=120, creationflags=flags).stdout
      except (OSError, subprocess.SubprocessError) as e:
        raise PseudoError("Could not list the PSLibrary recipes: %s" % e)
      self._catalogue = parse_catalogue(out.decode("utf-8", errors="replace"))
    candidates = self._catalogue.get((element, family, quality))
    return choose_recipe(candidates, quality) if candidates else ""

  def _generate(self, element: str, functional: str, family: str, quality: str,
                should_stop: Optional[Callable[[], bool]],
                on_output: Optional[Callable[[str], None]] = None) -> None:
    target = os.path.dirname(self.path(element, functional, family, quality))
    os.makedirs(target, exist_ok=True)
    prefix = self._prefix(element, functional, family, quality)
    recipe = self.tier_recipe(element, family, quality)
    if quality != RECOMMENDED and not recipe and on_output:
      on_output("Explicit electrons '%s' has no dataset for %s; using Standard.\n"
                % (TIER_NAMES.get(quality, quality), element))
    scratch = tempfile.mkdtemp(prefix="gen-%s-" % element, dir=target)
    try:
      with open(os.path.join(scratch, "pseudo.in"), "w") as f:
        f.write("&pseudo\n  element = '%s'\n  functional = '%s'\n  family = '%s'\n"
                "  quality = '%s'\n%s  prefix = '%s'\n/\n"
                % (element, functional, family, quality if recipe else RECOMMENDED,
                   "  recipe = '%s'\n" % recipe if recipe else "", prefix))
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
      with open(log, encoding="utf-8", errors="replace") as f:
        used = _recipe_from_log(f.read()) or recipe
      with open(os.path.join(target, prefix + ".recipe"), "w") as f:
        f.write(used + "\n")
      keep = (".oncv.log", ".xae", ".UPF") if family == "nc" else (".xae", ".UPF")
      for ext in keep:  # the UPF last: its presence marks a complete entry
        os.replace(os.path.join(scratch, prefix + ext), os.path.join(target, prefix + ext))
    finally:
      shutil.rmtree(scratch, ignore_errors=True)
