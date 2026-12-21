"""Calculation settings, independent of where they are stored.

`from_params` takes any getter; the service passes one backed by Olex2's
phil parameters, the tests a dictionary.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Callable, List, Optional, Tuple

from .functionals import BY_NAME, DEFAULT as DEFAULT_FUNCTIONAL, NAMES as FUNCTIONALS

# (value, display label); the order is the order shown in the GUI.
FAMILY_CHOICES = (("uspp", "Ultrasoft"), ("nc", "Norm-conserving"), ("paw", "PAW"))
PARTITION_CHOICES = (("embis_fixed_core", "Fixed-core EMBIS"), ("mbis", "MBIS"),
                     ("embis", "EMBIS"), ("hirshfeld", "Hirshfeld"), ("dsds", "DSDS"))
ACCURACY_CHOICES = (("test", "Test"), ("work", "Work"), ("publish", "Publish"))

FAMILIES = tuple(v for v, _ in FAMILY_CHOICES)
PARTITIONS = tuple(v for v, _ in PARTITION_CHOICES)
ACCURACY_MODES = tuple(v for v, _ in ACCURACY_CHOICES)


def _labels(choices) -> str:
  return ", ".join(label for _, label in choices)

class SettingsError(ValueError):
  pass


@dataclass(frozen=True)
class CalculationSettings:
  partition: str = "embis_fixed_core"
  functional: str = DEFAULT_FUNCTIONAL
  family: str = "nc"                               # atomic dataset type
  accuracy_mode: str = "work"
  recommended_cutoffs: bool = True                 # take the cutoffs from the UPF files
  ecutwfc: float = 40.0                            # used when recommended_cutoffs is off
  ecutrho: float = 200.0
  kpoints: Optional[Tuple[int, int, int]] = None   # None runs at Gamma
  conv_thr: float = 1e-8
  mixing_beta: float = 0.4
  threads: int = 1
  diagnostics: bool = False
  d_min_margin: float = 0.02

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
    if self.accuracy_mode not in ACCURACY_MODES:
      problems.append("Unknown accuracy %r; choose %s" % (self.accuracy_mode, _labels(ACCURACY_CHOICES)))
    if self.ecutwfc <= 0 or self.ecutrho < 4 * self.ecutwfc:
      problems.append("The density cutoff must be at least 4 x the wavefunction cutoff")
    if self.kpoints is not None and any(k < 1 for k in self.kpoints):
      problems.append("k-point grid entries must be positive")
    if self.threads < 1:
      problems.append("Threads must be at least 1")
    if problems:
      raise SettingsError("; ".join(problems))
    return self


def describe(s: CalculationSettings) -> List[str]:
  """The settings as the GUI names them."""
  label = lambda choices, value: dict(choices).get(value, value)
  cutoffs = ("recommended" if s.recommended_cutoffs
             else "%.0f / %.0f Ry (wavefunction / density)" % (s.ecutwfc, s.ecutrho))
  return [
    "Atomic datasets: " + label(FAMILY_CHOICES, s.family),
    "Functional: " + (BY_NAME[s.functional].label if s.functional in BY_NAME else s.functional),
    "Cutoffs: " + cutoffs,
    "k-points: " + ("gamma" if s.kpoints is None else " ".join(map(str, s.kpoints))),
    "Threads: %d" % s.threads,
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


def from_params(get: Callable[[str, Any], Any]) -> CalculationSettings:
  d = CalculationSettings()
  return CalculationSettings(
    partition=str(get("partition", d.partition)).strip().lower(),
    functional=str(get("functional", d.functional)).strip().lower(),
    family=str(get("family", d.family)).strip().lower(),
    accuracy_mode=str(get("accuracy_mode", d.accuracy_mode)).strip().lower(),
    recommended_cutoffs=_as_bool(get("recommended_cutoffs", d.recommended_cutoffs)),
    ecutwfc=float(get("ecutwfc", d.ecutwfc)),
    ecutrho=float(get("ecutrho", d.ecutrho)),
    kpoints=parse_kpoints(get("kpoints", "gamma")),
    conv_thr=float(get("conv_thr", d.conv_thr)),
    mixing_beta=float(get("mixing_beta", d.mixing_beta)),
    threads=max(1, int(float(get("threads", d.threads) or 1))),
    diagnostics=_as_bool(get("diagnostics", d.diagnostics)),
    d_min_margin=float(get("d_min_margin", d.d_min_margin)),
  ).validated()


def _as_bool(value: Any) -> bool:
  if isinstance(value, str):
    return value.strip().lower() in ("true", "1", "yes")
  return bool(value)
