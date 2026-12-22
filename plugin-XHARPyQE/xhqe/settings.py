"""Calculation settings, independent of where they are stored.

`from_params` takes any getter; the service passes one backed by Olex2's
phil parameters, the tests a dictionary.
"""
from __future__ import annotations

import os
from dataclasses import dataclass
from typing import Any, Callable, List, Optional, Tuple

from .functionals import BY_NAME, DEFAULT as DEFAULT_FUNCTIONAL, NAMES as FUNCTIONALS

# (value, display label); the order is the order shown in the GUI.
FAMILY_CHOICES = (("uspp", "Ultrasoft"), ("nc", "Norm-conserving"), ("paw", "PAW"))
# "Explicit electrons": the PSLibrary recipe tiers (USPP and PAW) under names that
# need no pseudopotential background; see pseudo.py.
QUALITY_CHOICES = (("recommended", "Standard"), ("high", "More (slower)"), ("low", "Fewer (faster)"))
PARTITION_CHOICES = (("hirshfeld", "Hirshfeld"), ("embis_fixed_core", "Fixed-core EMBIS"),
                     ("mbis", "MBIS"), ("embis", "EMBIS"), ("dsds", "DSDS"))
ACCURACY_CHOICES = (("test", "Test"), ("work", "Work"), ("publish", "Publish"))
SPIN_CHOICES = (("closed", "Closed shell"), ("unpaired", "Unpaired electrons"),
                ("sites", "Site moments"))
SPIN_MODES = tuple(v for v, _ in SPIN_CHOICES)

FAMILIES = tuple(v for v, _ in FAMILY_CHOICES)
QUALITIES = tuple(v for v, _ in QUALITY_CHOICES)
PARTITIONS = tuple(v for v, _ in PARTITION_CHOICES)
ACCURACY_MODES = tuple(v for v, _ in ACCURACY_CHOICES)


def _labels(choices) -> str:
  return ", ".join(label for _, label in choices)

class SettingsError(ValueError):
  pass


@dataclass(frozen=True)
class CalculationSettings:
  partition: str = "hirshfeld"
  functional: str = DEFAULT_FUNCTIONAL
  family: str = "nc"                               # atomic dataset type
  dataset_quality: str = "recommended"             # PSLibrary tier (USPP, PAW); NC has one
  accuracy_mode: str = "work"
  recommended_cutoffs: bool = True                 # take the cutoffs from the UPF files
  ecutwfc: float = 40.0                            # used when recommended_cutoffs is off
  ecutrho: float = 200.0
  kpoints: Optional[Tuple[int, int, int]] = None   # None runs at Gamma
  conv_thr_per_atom: float = 1e-7                 # Ry; QE conv_thr = this x atoms in the cell
  mixing_beta: float = 0.4
  spin_mode: str = "closed"                        # closed, unpaired or sites (SPIN_CHOICES)
  unpaired_electrons: float = 0.0                  # per asymmetric unit, unpaired mode only
  site_moments: str = ""                           # "Cu1 1 Cu2 -1": signed starting moments
  spin_flip_ops: str = ""                          # operations that reverse them (see spin.py)
  threads: int = 0                                 # 0: all cores but one (auto)
  diagnostics: bool = False
  d_min_margin: float = 0.02

  @property
  def thread_count(self) -> int:
    """OpenMP threads to run with: the setting, or for auto every logical core but
    one, which stays free for Olex2 and file handling (as NoSpherA2 advises)."""
    return self.threads or max(1, (os.cpu_count() or 1) - 1)

  def validated(self) -> "CalculationSettings":
    problems: List[str] = []
    if self.partition not in PARTITIONS:
      problems.append("Unknown partition %r; choose %s" % (self.partition, _labels(PARTITION_CHOICES)))
    elif self.partition == "embis" and self.family != "paw":
      problems.append("EMBIS on the all-electron density requires PAW datasets; "
                      "use Fixed-core EMBIS with %s" % dict(FAMILY_CHOICES).get(self.family, self.family))
    if self.functional not in FUNCTIONALS:
      problems.append("Unknown functional %r" % self.functional)
    if self.family not in FAMILIES:
      problems.append("Unknown atomic dataset type %r; choose %s"
                      % (self.family, _labels(FAMILY_CHOICES)))
    elif self.functional in BY_NAME and self.family not in BY_NAME[self.functional].families:
      problems.append("%s requires norm-conserving pseudopotentials" % BY_NAME[self.functional].label)
    if self.dataset_quality not in QUALITIES:
      problems.append("Unknown explicit-electrons choice %r; choose %s"
                      % (self.dataset_quality, _labels(QUALITY_CHOICES)))
    if self.accuracy_mode not in ACCURACY_MODES:
      problems.append("Unknown accuracy %r; choose %s" % (self.accuracy_mode, _labels(ACCURACY_CHOICES)))
    if self.ecutwfc <= 0 or self.ecutrho < 4 * self.ecutwfc:
      problems.append("The density cutoff must be at least 4 x the wavefunction cutoff")
    if self.kpoints is not None and any(k < 1 for k in self.kpoints):
      problems.append("k-point grid entries must be positive")
    if self.spin_mode not in SPIN_MODES:
      problems.append("Unknown spin mode %r; choose %s" % (self.spin_mode, _labels(SPIN_CHOICES)))
    if not self.unpaired_electrons >= 0:
      problems.append("Unpaired electrons must be zero or positive")
    if not self.conv_thr_per_atom > 0:
      problems.append("The SCF threshold per atom must be positive")
    if self.threads < 0:
      problems.append("Threads must be auto or at least 1")
    if problems:
      raise SettingsError("; ".join(problems))
    return self


def describe(s: CalculationSettings) -> List[str]:
  """The settings as the GUI names them."""
  label = lambda choices, value: dict(choices).get(value, value)
  cutoffs = ("recommended" if s.recommended_cutoffs
             else "%.0f / %.0f Ry (wavefunction / density)" % (s.ecutwfc, s.ecutrho))
  return [
    "Atomic datasets: " + label(FAMILY_CHOICES, s.family)
    + ("" if s.family == "nc" else
       ", explicit electrons: " + label(QUALITY_CHOICES, s.dataset_quality)),
    "Functional: " + (BY_NAME[s.functional].label if s.functional in BY_NAME else s.functional),
    "Cutoffs: " + cutoffs,
    "k-points: " + ("gamma" if s.kpoints is None else " ".join(map(str, s.kpoints))),
    "Spin: " + {"closed": "closed shell",
                "unpaired": "%g unpaired electron(s) per asymmetric unit" % s.unpaired_electrons,
                "sites": "site moments %s%s"
                         % (s.site_moments or "(none)",
                            "; reversed by " + s.spin_flip_ops if s.spin_flip_ops else "")
                }.get(s.spin_mode, s.spin_mode),
    "Threads: %s" % ("auto (%d)" % s.thread_count if not s.threads else s.threads),
    "Partition: " + label(PARTITION_CHOICES, s.partition),
    "Accuracy: " + label(ACCURACY_CHOICES, s.accuracy_mode),
  ]


def parse_kpoints(text: Any) -> Optional[Tuple[int, int, int]]:
  """'gamma' or '' gives None; '2 2 1' or '2,2,1' gives a grid."""
  text = str(text or "").strip().lower()
  if text in ("", "gamma", "g", "1 1 1"):
    return None
  parts = text.replace(",", " ").split()
  try:
    grid = tuple(int(p) for p in parts)
  except ValueError:
    raise SettingsError("k-points must be 'gamma' or three integers such as '2 2 1', not %r" % text)
  if len(grid) == 1:
    grid = grid * 3
  if len(grid) != 3:
    raise SettingsError("k-points must be 'gamma' or three integers such as '2 2 1', not %r" % text)
  return grid


def parse_threads(value) -> int:
  """'auto', blank or 0 -> 0 (all cores but one); otherwise a thread count."""
  text = str(value if value is not None else "").strip().lower()
  if text in ("", "auto", "0", "all"):
    return 0
  try:
    return max(0, int(float(text)))
  except ValueError:
    raise SettingsError("Threads must be auto or a number, not %r" % value)


def from_params(get: Callable[[str, Any], Any]) -> CalculationSettings:
  d = CalculationSettings()
  return CalculationSettings(
    partition=str(get("partition", d.partition)).strip().lower(),
    functional=str(get("functional", d.functional)).strip().lower(),
    family=str(get("family", d.family)).strip().lower(),
    dataset_quality=str(get("dataset_quality", d.dataset_quality) or d.dataset_quality).strip().lower(),
    accuracy_mode=str(get("accuracy_mode", d.accuracy_mode)).strip().lower(),
    recommended_cutoffs=_as_bool(get("recommended_cutoffs", d.recommended_cutoffs)),
    ecutwfc=float(get("ecutwfc", d.ecutwfc)),
    ecutrho=float(get("ecutrho", d.ecutrho)),
    kpoints=parse_kpoints(get("kpoints", "gamma")),
    conv_thr_per_atom=float(get("conv_thr_per_atom", d.conv_thr_per_atom)),
    mixing_beta=float(get("mixing_beta", d.mixing_beta)),
    spin_mode=str(get("spin_mode", d.spin_mode) or d.spin_mode).strip().lower(),
    unpaired_electrons=float(get("unpaired_electrons", d.unpaired_electrons) or 0),
    site_moments=str(get("site_moments", d.site_moments) or "").strip(),
    spin_flip_ops=str(get("spin_flip_ops", d.spin_flip_ops) or "").strip(),
    threads=parse_threads(get("threads", d.threads)),
    diagnostics=_as_bool(get("diagnostics", d.diagnostics)),
    d_min_margin=float(get("d_min_margin", d.d_min_margin)),
  ).validated()


def _as_bool(value: Any) -> bool:
  if isinstance(value, str):
    return value.strip().lower() in ("true", "1", "yes")
  return bool(value)
