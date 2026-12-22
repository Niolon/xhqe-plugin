"""Read the current Olex2 structure into a P1Cell and a P1 reflection list.

All crystallography is delegated to cctbx: the unit cell from the
orthogonalisation matrix, orbits from sym_equiv_sites (special positions
included), reflections from miller.build_set(...).expand_to_p1().
"""
from __future__ import annotations

from typing import List, Tuple

from .crystal import HKL, CellAtom, P1Cell


class StructureError(ValueError):
  pass


def _adapter():
  from cctbx_olex_adapter import OlexCctbxAdapter
  return OlexCctbxAdapter()


def _cell_vectors(unit_cell):
  o = unit_cell.orthogonalization_matrix()   # row-major; columns are a, b, c
  return tuple(tuple(float(o[3 * r + c]) for r in range(3)) for c in range(3))


def p1_cell_from(xray_structure) -> P1Cell:
  from cctbx.eltbx import tiny_pse

  xs = xray_structure
  scatterers = xs.scatterers()
  partial = [sc.label for sc in scatterers if sc.occupancy < 0.999]
  if partial:
    raise StructureError(
      "XHARPy-QE needs a fully ordered cell; partially occupied atoms: "
      + " ".join(partial[:10]) + (" ..." if len(partial) > 10 else ""))

  atoms: List[CellAtom] = []
  representatives: List[int] = []
  u_iso: List[float] = []
  masses = {}
  electrons = 0
  charges: List[int] = []
  for index, sc in enumerate(scatterers):
    element = sc.element_symbol()
    if not element:
      raise StructureError("Cannot determine the element of %s (%s)." % (sc.label, sc.scattering_type))
    equiv = xs.sym_equiv_sites(sc.site)
    orbit = equiv.coordinates()
    op_indices = list(equiv.sym_op_indices())
    # The representative must be the identity image: its column in the table is
    # this atom's form factor. Wrapping into the cell is a pure translation and
    # leaves form factors (taken about the atom's own position) unchanged.
    first = [a - b for a, b in zip(orbit[0], sc.site)]
    if any(abs(d - round(d)) > 1e-6 for d in first):
      raise StructureError("Unexpected symmetry orbit order for %s." % sc.label)
    representatives.append(len(atoms))
    u_iso.append(float(sc.u_iso_or_equiv(xs.unit_cell())))
    for site, op_index in zip(orbit, op_indices):
      atoms.append(CellAtom(element, tuple(float(x) % 1.0 for x in site), index, int(op_index)))
    electrons += int(round(sc.electron_count())) * len(orbit)
    try:
      neutral = int(tiny_pse.table(element).atomic_number())
    except Exception:
      neutral = int(round(sc.electron_count()))
    charges.append(neutral - int(round(sc.electron_count())))
    if element not in masses:
      try:
        masses[element] = float(tiny_pse.table(element).weight())
      except Exception:
        masses[element] = 1.0
  return P1Cell(
    cell_vectors=_cell_vectors(xs.unit_cell()),
    atoms=tuple(atoms),
    labels=tuple(sc.label for sc in scatterers),
    representatives=tuple(representatives),
    electrons=electrons,
    masses=tuple(masses.items()),
    asu_count=int(xs.space_group().order_z()),
    operations=tuple((tuple(float(v) for v in op.r().as_double()),
                      tuple(float(v) for v in op.t().as_double()))
                     for op in (xs.space_group()(i) for i in range(xs.space_group().order_z()))),
    operation_labels=tuple(xs.space_group()(i).as_xyz()
                           for i in range(xs.space_group().order_z())),
    u_iso=tuple(u_iso),
    charges=tuple(charges),
  )


def p1_reflections(xray_structure, d_min: float) -> List[HKL]:
  """Every P1 reflection, Friedel mates included, out to d_min."""
  from cctbx import miller
  full = miller.build_set(xray_structure.crystal_symmetry(), anomalous_flag=True,
                          d_min=d_min).expand_to_p1()
  return sorted(tuple(int(i) for i in hkl) for hkl in full.indices())


def current_cell() -> P1Cell:
  """The loaded structure as a P1 cell, without reflections (for the spin table)."""
  return p1_cell_from(_adapter().xray_structure())


def current_structure(d_min_margin: float = 0.02) -> Tuple[P1Cell, List[HKL]]:
  """The structure loaded in Olex2 and the reflections a table for it must cover.

  The table extends slightly past the data resolution so that it stays valid
  when the hkl filter or twin domains change between cycles.

  Grown structures need no special handling: the cctbx structure comes from
  the refinement model, which is always the asymmetric unit, and the periodic
  calculation builds the complete cell from it whatever is displayed.
  """
  from olexFunctions import OV

  parts = OV.ListParts()
  if parts and len([p for p in parts if int(p) != 0]) > 0:
    raise StructureError("Disordered (PART) structures are not supported by XHARPy-QE yet.")
  adapter = _adapter()
  xs = adapter.xray_structure()
  adapter.initialise_reflections()
  d_min = adapter.reflections.f_sq_obs.d_min() * (1.0 - d_min_margin)
  return p1_cell_from(xs), p1_reflections(xs, d_min)
