"""Exchange-correlation functionals offered by the plugin.

Ordered by the functional campaign, best first (mean HAR wR2 excess over the
best refinement per structure, in %): R2SCAN 0.05 (NC 80/320 control arm),
then the USPP 40/200 matrix: TH-FCO 1.05, TH-FC 1.07, TH4 1.45, HCTH/407 2.18,
RPBE 2.35, PBEmol 2.41, OLYP 2.88, PBE 3.00. The first entry is the default.
Functionals that did poorly in the campaign are deliberately not offered.

R2SCAN is a meta-GGA; QE runs meta-GGAs only with norm-conserving
pseudopotentials, so it requires the NC family.

Every functional runs on PBE-generated pseudopotentials with the SCF
functional set through QE's `input_dft` in the Libxc index notation QE >= 7
requires. The strings follow the campaign runner exactly, and QE's resolved
index tuple is checked against `xc_ids` after every run (QE moves complete
xc functionals into the correlation slot). Libxc IDs agree with the
xc_functional_keys table in xharpy-qe-0.1.0-91e7793 and with
https://libxc.gitlab.io/functionals/.
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Dict, Optional, Tuple

PSEUDO_FUNCTIONAL = "pbe"

XCIds = Tuple[int, int, int, int, int, int, int]


@dataclass(frozen=True)
class Functional:
  name: str                     # parameter value
  label: str                    # display name
  exchange: int                 # Libxc exchange, or the complete xc functional
  correlation: Optional[int]    # Libxc correlation; None for complete xc functionals
  references: Tuple[str, ...] = ()   # citation keys (citation_data.py)
  meta: bool = False            # meta-GGA: QE's meta slots, NC pseudopotentials only

  @property
  def families(self) -> Tuple[str, ...]:
    return ("nc",) if self.meta else ("nc", "uspp", "paw")

  @property
  def input_dft(self) -> Optional[str]:
    """None when the pseudopotential functional is already the right one."""
    if self.name == PSEUDO_FUNCTIONAL:
      return None
    if self.meta:
      return "XC-000I-000I-000I-000I-%03dL-%03dL" % (self.exchange, self.correlation)
    if self.correlation is None:
      return "XC-000I-000I-%03dL-000I" % self.exchange
    return "XC-000I-000I-%03dL-%03dL" % (self.exchange, self.correlation)

  @property
  def xc_ids(self) -> Optional[XCIds]:
    """The index tuple QE must report for input_dft."""
    if self.input_dft is None:
      return None
    if self.meta:
      return (0, 0, 0, 0, 0, self.exchange, self.correlation)
    if self.correlation is None:
      return (0, 0, 0, self.exchange, 0, 0, 0)
    return (0, 0, self.exchange, self.correlation, 0, 0, 0)


CATALOGUE: Tuple[Functional, ...] = (
  Functional("r2scan", "R2SCAN", 497, 498, meta=True,
             references=("r2scan",)),
  Functional("thfco", "TH-FCO", 199, None,
             references=("th_fc",)),
  Functional("thfc", "TH-FC", 197, None,
             references=("th_fc",)),
  Functional("th4", "TH4", 157, None,
             references=("th4",)),
  Functional("hcth407", "HCTH/407", 164, None,
             references=("hcth407",)),
  Functional("rpbe", "RPBE", 117, 130,
             references=("rpbe",)),
  Functional("pbemol", "PBEmol", 49, 272,
             references=("pbemol",)),
  Functional("olyp", "OLYP", 110, 131,
             references=("optx", "lyp")),
  Functional("pbe", "PBE", 101, 130,
             references=("pbe", "pbe_erratum")),
)
DEFAULT = CATALOGUE[0].name

BY_NAME: Dict[str, Functional] = {f.name: f for f in CATALOGUE}
NAMES = tuple(f.name for f in CATALOGUE)

_RESOLVED = re.compile(r"Exchange-correlation=.*\n\s*\(\s*((?:-?\d+\s+){6}-?\d+)\s*\)")


def get(name: str) -> Functional:
  return BY_NAME[name]


def for_family(family: str) -> Tuple[Functional, ...]:
  """The functionals usable with a pseudopotential family, best first."""
  return tuple(f for f in CATALOGUE if family in f.families)


def compatible(name: str, family: str) -> str:
  """`name` if it works with `family`, otherwise the best functional that does."""
  if name in BY_NAME and family in BY_NAME[name].families:
    return name
  return for_family(family)[0].name


def resolved_xc_ids(qe_output: str) -> Optional[XCIds]:
  """The index tuple QE printed for the functional it actually used."""
  match = _RESOLVED.search(qe_output)
  if match is None:
    return None
  return tuple(int(v) for v in match.group(1).split())
