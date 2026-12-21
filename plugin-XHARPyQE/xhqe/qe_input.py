"""Writers for the files xharpy-qe.x reads: pw.in, xharpy.in, the hkl list and,
for DSDS with model ADPs, the ADP list.

Pure functions of a P1Cell, the settings and the pseudopotential file names.
"""
from __future__ import annotations

import math
from typing import Dict, Iterable, List, Optional, Sequence

from . import functionals
from .crystal import HKL, P1Cell
from .settings import CalculationSettings
from .spin import Species, SpinSetup

BOHR_PER_ANGSTROM = 1.0 / 0.529177210903
PREFIX = "xhqe"
OUTDIR = "qe_tmp"
PSEUDO_DIR = "pseudo"


def _q(text: str) -> str:
  """Fortran string literal."""
  return "'" + str(text).replace("'", "''") + "'"


def _f(value: float) -> str:
  return ("%.10e" % value).replace("e", "d")


def species_of(cell: P1Cell, spin: Optional[SpinSetup] = None):
  """(species, species index per cell atom): one per element unless site moments split them."""
  if spin is not None:
    return list(spin.species), list(spin.atom_species)
  species = [Species(e, e, 0.0) for e in cell.elements]
  index = {s.element: i for i, s in enumerate(species)}
  return species, [index[a.element] for a in cell.atoms]


def pw_input(cell: P1Cell, pseudo_files: Dict[str, str],
             settings: CalculationSettings, restart: bool,
             spin: Optional[SpinSetup] = None,
             z_valence: Optional[Dict[str, float]] = None) -> str:
  """QE SCF input. `pseudo_files` maps element to a file name inside PSEUDO_DIR.

  A polarised `spin` runs a collinear SCF (nspin = 2) with the cell moment fixed
  by tot_magnetization, which QE's fixed occupations require. Species carrying a
  starting moment get starting_magnetization = moment / valence charge
  (`z_valence` per element), clipped to +-1; it is only the starting guess.
  """
  elements = cell.elements
  masses = cell.mass_of
  species, atom_species = species_of(cell, spin)
  missing = [e for e in elements if e not in pseudo_files]
  if missing:
    raise ValueError("No pseudopotential for " + " ".join(missing))

  control = [
    "calculation = 'scf'",
    "prefix = " + _q(PREFIX),
    "outdir = " + _q("./" + OUTDIR),
    "pseudo_dir = " + _q("./" + PSEUDO_DIR),
  ]
  system = [
    "ibrav = 0",
    "nat = %d" % len(cell.atoms),
    "ntyp = %d" % len(species),
    "ecutwfc = %s" % _f(settings.ecutwfc),
    "ecutrho = %s" % _f(settings.ecutrho),
  ]
  if spin is not None and spin.polarised:
    system += ["nspin = 2", "tot_magnetization = %d" % spin.tot_magnetization]
    for i, s in enumerate(species, start=1):
      if s.moment:
        z = (z_valence or {}).get(s.element)
        if not z:
          raise ValueError("No valence charge for %s to set its starting moment" % s.element)
        system.append("starting_magnetization(%d) = %s"
                      % (i, _f(max(-1.0, min(1.0, s.moment / z)))))
  input_dft = functionals.get(settings.functional).input_dft
  if input_dft:
    system.append("input_dft = " + _q(input_dft))
  electrons = [
    "conv_thr = %s" % _f(settings.conv_thr_per_atom * max(1, len(cell.atoms))),
    "mixing_beta = %s" % _f(settings.mixing_beta),
  ]
  if restart:
    electrons += ["startingpot = 'file'", "startingwfc = 'file'"]

  lines: List[str] = []
  for name, entries in (("CONTROL", control), ("SYSTEM", system), ("ELECTRONS", electrons)):
    lines.append("&" + name)
    lines += ["  " + e for e in entries]
    lines.append("/")
  lines.append("ATOMIC_SPECIES")
  for s in species:
    lines.append("  %-3s %10.5f  %s" % (s.name, masses.get(s.element, 1.0), pseudo_files[s.element]))
  lines.append("CELL_PARAMETERS angstrom")
  for v in cell.cell_vectors:
    lines.append("  %18.12f %18.12f %18.12f" % tuple(v))
  lines.append("ATOMIC_POSITIONS crystal")
  for atom, k in zip(cell.atoms, atom_species):
    lines.append("  %-3s %16.12f %16.12f %16.12f" % ((species[k].name,) + tuple(atom.frac)))
  if settings.kpoints is None:
    lines.append("K_POINTS gamma")
  else:
    lines.append("K_POINTS automatic")
    lines.append("  %d %d %d 0 0 0" % tuple(settings.kpoints))
  return "\n".join(lines) + "\n"


def xharpy_input(cell: P1Cell, settings: CalculationSettings, hkl_file: str,
                 output_file: str, state_file: str,
                 companions: Optional[Dict[str, str]] = None,
                 adp_file: Optional[str] = None,
                 spin: Optional[SpinSetup] = None) -> str:
  """`companions` maps element to its .xae file inside PSEUDO_DIR; required for NC and USPP.
  `adp_file` (DSDS only) names the file written by dsds_adp_text."""
  entries = [
    "protocol_version = 1",
    "partition = " + _q(settings.partition),
    "hkl_file = " + _q(hkl_file),
    "output_file = " + _q(output_file),
    "output_format = 'tscb'",
    "scatterer_labels = " + _q(" ".join(cell.labels)),
    "scatterer_atom_indices = " + _q(" ".join(str(i + 1) for i in cell.representatives)),
    "accuracy_mode = " + _q(settings.accuracy_mode),
    "diagnostics = " + (".true." if settings.diagnostics else ".false."),
  ]
  if settings.family != "paw":
    missing = [e for e in cell.elements if e not in (companions or {})]
    if missing:
      raise ValueError("No reconstruction companion for " + " ".join(missing))
    entries += ["nonpaw_mode = 'qe_valence_core'", "core_source = 'auto'",
                "ae_reconstruction = 'matched'"]
    # one per QE species, in pw.in order; split species share their element's file
    entries += ["reconstruction_file(%d) = %s"
                % (i, _q("./%s/%s" % (PSEUDO_DIR, companions[s.element])))
                for i, s in enumerate(species_of(cell, spin)[0], start=1)]
  if settings.partition == "dsds" and adp_file:
    entries.append("dsds_adp_file = " + _q(adp_file))
  if settings.partition != "hirshfeld":
    entries.append("partition_state_file = " + _q(state_file))
    # An absent state (first cycle, or discarded by the restart heuristic) is a fresh fit.
    entries.append("partition_state_restart = .true.")
  return "&XHARPY\n" + "".join("  %s\n" % e for e in entries) + "/\n"


def dsds_adp_text(cell: P1Cell) -> str:
  """`atom_index U_iso` lines (one-based QE atom, A^2) for dsds_adp_file.

  One line per asymmetric-unit atom, at its representative; xharpy-qe.x applies
  it to the whole orbit. Atoms without a positive U keep the XHARPy-QE default.
  """
  if len(cell.u_iso) != len(cell.labels):
    raise ValueError("No displacement parameters for the DSDS ADP file")
  lines = ["# atom_index U_iso(A^2), from the current model"]
  lines += ["%d %.6f  # %s" % (i + 1, u, label)
            for i, u, label in zip(cell.representatives, cell.u_iso, cell.labels) if u > 0]
  return "\n".join(lines) + "\n"


def hkl_text(indices: Iterable[HKL]) -> str:
  return "".join("%4d %4d %4d\n" % hkl for hkl in indices)


def minimum_ecutrho(cell: P1Cell, indices: Sequence[HKL]) -> float:
  """Smallest ecutrho (Ry) whose FFT grid resolves every requested Miller index.

  QE sizes axis i as nr_i >= 2 * sqrt(ecutrho) * |a_i| / (2 pi) + 1 (bohr units);
  xharpy-qe.x needs nr_i > 2 * max|h_i|.
  """
  hmax = [max((abs(hkl[i]) for hkl in indices), default=0) for i in range(3)]
  need = 0.0
  for h, v in zip(hmax, cell.cell_vectors):
    length = math.sqrt(sum(c * c for c in v)) * BOHR_PER_ANGSTROM
    need = max(need, (2.0 * math.pi * h / length) ** 2)
  return need
