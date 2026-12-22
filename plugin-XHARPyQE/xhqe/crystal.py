"""The P1 unit cell handed from the Olex2/cctbx side (olex_model) to the input writers.

Plain data only: the symmetry expansion itself is done by cctbx.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import List, Tuple

Vec3 = Tuple[float, float, float]
Mat3 = Tuple[Vec3, Vec3, Vec3]
HKL = Tuple[int, int, int]


@dataclass(frozen=True)
class CellAtom:
  element: str
  frac: Vec3
  asym_index: int
  op_index: int = 0                 # the space-group operation that made this image


@dataclass(frozen=True)
class P1Cell:
  cell_vectors: Mat3                # rows a, b, c in Angstrom, Cartesian
  atoms: Tuple[CellAtom, ...]       # the complete, ordered unit cell
  labels: Tuple[str, ...]           # one per asymmetric-unit atom
  representatives: Tuple[int, ...]  # zero-based index into atoms, one per label
  electrons: int                    # of the neutral cell
  masses: Tuple[Tuple[str, float], ...] = ()
  u_iso: Tuple[float, ...] = ()     # A^2, one per label (U_iso or U_eq); empty if unknown
  asu_count: int = 1                # asymmetric units in the cell (space-group order_z)
  # space-group operations in cctbx order (op_index): rotation row-major, translation
  operations: Tuple[Tuple[Tuple[float, ...], Tuple[float, ...]], ...] = ()
  operation_labels: Tuple[str, ...] = ()   # the same as x,y,z strings
  charges: Tuple[int, ...] = ()     # formal charge of each label's scattering type (Fe2+: 2)

  @property
  def net_charge(self) -> int:
    """Formal charge of the whole cell from ionic scattering types; 0 when neutral."""
    if not self.charges:
      return 0
    return sum(self.charges[atom.asym_index] for atom in self.atoms)

  @property
  def elements(self) -> List[str]:
    """Distinct elements in order of first appearance."""
    seen: List[str] = []
    for atom in self.atoms:
      if atom.element not in seen:
        seen.append(atom.element)
    return seen

  @property
  def mass_of(self):
    return dict(self.masses)
