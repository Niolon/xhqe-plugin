"""One form-factor calculation: inputs in, .tscb out.

The work folder persists between HAR cycles. The previous cycle's density,
wavefunctions and MBIS/EMBIS partition seed the next run when the model only
moved a little (restart_verdict); otherwise that state is discarded and the
run starts from scratch. A restart is only a starting guess, so a wrong call
costs SCF iterations, never correctness, and a restarted run that fails is
repeated from scratch once.
"""
from __future__ import annotations

import json
import math
import os
import shutil
from dataclasses import dataclass, replace
from typing import Callable, Dict, List, Optional

from . import functionals, process, pseudo, qe_input, spin as spin_mod
from .binaries import Toolchain
from .crystal import HKL, P1Cell
from .pseudo import PseudoLibrary
from .settings import CalculationSettings

PW_INPUT = "pw.in"
HKL_FILE = "xharpy.hkl"
ADP_FILE = "dsds.adp"
STATE_FILE = "partition.state"
SNAPSHOT_FILE = "previous_cycle.json"

MAX_SHIFT = 0.3          # Angstrom; HAR moves atoms by <~0.1 A per cycle, model edits by ~1 A
MAX_CELL_CHANGE = 0.01   # Angstrom, per cell-vector component


class CalculationError(RuntimeError):
  pass


@dataclass(frozen=True)
class Result:
  table: str       # the .tscb file
  metadata: str    # <table>.model.json, may be missing
  log: str
  settings: CalculationSettings   # as used, with the resolved cutoffs
  unpaired: int = 0                # unpaired electrons in the cell; 0 = closed shell
  spin: str = "closed shell"       # the spin state as used, for the record
  recipes: str = ""                # 'O O-n-kjpaw_psl.1.0.0; H ...': the dataset recipes used


def snapshot(cell: P1Cell, settings: CalculationSettings, spin: str = "closed shell") -> dict:
  """What restart_verdict compares between consecutive cycles (JSON-compatible)."""
  return json.loads(json.dumps({
    "settings": {"functional": settings.functional, "family": settings.family,
                 "quality": pseudo.effective_quality(settings.family, settings.dataset_quality),
                 "cutoffs": [settings.ecutwfc, settings.ecutrho], "kpoints": settings.kpoints,
                 "spin": spin},
    "elements": [a.element for a in cell.atoms],
    "cell": [list(v) for v in cell.cell_vectors],
    "positions": [list(a.frac) for a in cell.atoms],
  }))


def _largest_shift(cell_vectors, old_positions, new_positions) -> float:
  """Largest atomic displacement in Angstrom, up to lattice translations."""
  largest = 0.0
  for x, y in zip(old_positions, new_positions):
    d = [a - b - round(a - b) for a, b in zip(x, y)]
    cart = [sum(d[j] * cell_vectors[j][i] for j in range(3)) for i in range(3)]
    largest = max(largest, math.sqrt(sum(c * c for c in cart)))
  return largest


def restart_verdict(previous: Optional[dict], current: dict) -> Optional[str]:
  """None when the previous cycle may seed this run, otherwise why it may not."""
  if previous is None:
    return "no previous cycle"
  if previous.get("settings") != current["settings"]:
    return "calculation settings changed"
  if previous.get("elements") != current["elements"]:
    return "atoms were added, removed or changed type"
  change = max(abs(a - b) for u, v in zip(previous["cell"], current["cell"]) for a, b in zip(u, v))
  if change > MAX_CELL_CHANGE:
    return "the unit cell changed"
  shift = _largest_shift(current["cell"], previous["positions"], current["positions"])
  if shift > MAX_SHIFT:
    return "atoms moved by up to %.2f A" % shift
  return None


def _load_snapshot(work_dir: str) -> Optional[dict]:
  path = os.path.join(work_dir, SNAPSHOT_FILE)
  if not os.path.isfile(path):
    return None
  try:
    with open(path, encoding="utf-8") as f:
      return json.load(f)
  except ValueError:
    return None


def _save_snapshot(work_dir: str, state: dict) -> None:
  with open(os.path.join(work_dir, SNAPSHOT_FILE), "w", encoding="utf-8") as f:
    json.dump(state, f)


def _discard_restart_data(work_dir: str) -> None:
  shutil.rmtree(os.path.join(work_dir, qe_input.OUTDIR), ignore_errors=True)
  for name in (STATE_FILE, STATE_FILE + ".previous"):
    if os.path.exists(os.path.join(work_dir, name)):
      os.remove(os.path.join(work_dir, name))


def _has_qe_restart(work_dir: str) -> bool:
  return os.path.isfile(os.path.join(
    work_dir, qe_input.OUTDIR, qe_input.PREFIX + ".save", "data-file-schema.xml"))


def _write(work_dir: str, file_name: str, text: str) -> None:
  with open(os.path.join(work_dir, file_name), "w", encoding="ascii", newline="\n") as f:
    f.write(text)


def _stage(work_dir: str, sources: Dict[str, str]) -> Dict[str, str]:
  """Copy dataset files next to pw.in: QE then never sees paths with spaces or odd characters.
  Returns element -> file name inside PSEUDO_DIR."""
  target = os.path.join(work_dir, qe_input.PSEUDO_DIR)
  os.makedirs(target, exist_ok=True)
  names = {}
  for element, src in sources.items():
    name = os.path.basename(src)
    dst = os.path.join(target, name)
    if not os.path.isfile(dst) or os.path.getsize(dst) != os.path.getsize(src):
      shutil.copyfile(src, dst)
    names[element] = name
  return names


def spin_setup(cell: P1Cell, settings: CalculationSettings) -> spin_mod.SpinSetup:
  """The spin state for these settings (see spin.py); errors as CalculationError.
  Only the fields of the selected spin mode count, so switching back to closed
  shell needs no clearing of the others."""
  try:
    if settings.spin_mode == "unpaired":
      return spin_mod.setup(cell, settings.unpaired_electrons)
    if settings.spin_mode == "sites":
      return spin_mod.setup(cell, 0.0, settings.site_moments, settings.spin_flip_ops)
    return spin_mod.setup(cell, 0.0)
  except spin_mod.SpinError as e:
    raise CalculationError(str(e))


def unpaired_in_cell(cell: P1Cell, settings: CalculationSettings) -> int:
  """Unpaired electrons of the whole cell; 0 runs closed-shell."""
  return spin_setup(cell, settings).tot_magnetization


def require_neutral(cell: P1Cell, requested_charge: int = 0) -> None:
  """The periodic calculation is of a neutral cell: refuse a model whose ionic
  scattering types, or a requested charge, say otherwise."""
  if requested_charge:
    raise CalculationError(
      "The NoSpherA2 Charge is %+d, but XHARPy-QE computes a periodic, neutral unit "
      "cell. Set Charge to 0; counter-ions belong in the model." % requested_charge)
  net = cell.net_charge
  if net:
    ions = ", ".join("%s %+d" % (l, q) for l, q in zip(cell.labels, cell.charges) if q)
    raise CalculationError(
      "The unit cell carries a net charge of %+d from the ionic scattering types "
      "(%s). XHARPy-QE computes a neutral cell: complete the model (counter-ions, "
      "hydrogen atoms) or use neutral scattering types." % (net, ions))


def _require_features(settings: CalculationSettings, toolchain: Toolchain) -> None:
  """Refuse options the installed executables predate, before any work is done."""
  from .binaries import supports
  if settings.partition == "dsds" and not supports(toolchain.qe, "dsds_adp_file"):
    raise CalculationError(
      "The installed XHARPy-QE executables (%s) predate DSDS partitioning; update them "
      "with spy.XHARPyQE.install() or choose another partition." % toolchain.name)


def _check_functional(log: str, settings: CalculationSettings) -> None:
  """Refuse a table computed with anything but the requested functional."""
  expected = functionals.get(settings.functional).xc_ids
  if expected is None or not os.path.isfile(log):
    return
  with open(log, encoding="utf-8", errors="replace") as f:
    resolved = functionals.resolved_xc_ids(f.read())
  if resolved is None:
    return  # QE stopped before printing it; the run error says why
  if resolved != expected:
    raise CalculationError("QE resolved %s to XC indices %s instead of %s; see %s"
                           % (settings.functional, resolved, expected, log))


def resolve_cutoffs(settings: CalculationSettings, upf_paths: List[str],
                    needed_ecutrho: float) -> CalculationSettings:
  """Apply the recommended cutoffs and make sure the FFT grid resolves the data."""
  if settings.recommended_cutoffs:
    wfc, rho = pseudo.recommended_cutoffs(upf_paths)
    rho = max(rho, 4.0 * wfc, float(math.ceil(needed_ecutrho)))
    return replace(settings, ecutwfc=wfc, ecutrho=rho)
  if settings.ecutrho < needed_ecutrho:
    raise CalculationError(
      "ecutrho = %.0f Ry cannot resolve the highest Miller index; use at least %.0f Ry."
      % (settings.ecutrho, math.ceil(needed_ecutrho)))
  return settings


def compute(cell: P1Cell, reflections: List[HKL], settings: CalculationSettings,
            toolchain: Toolchain, pseudos: PseudoLibrary, work_dir: str, name: str,
            on_output: Optional[Callable[[str], None]] = None,
            should_stop: Optional[Callable[[], bool]] = None) -> Result:
  if not reflections:
    raise CalculationError("No reflections to compute.")
  require_neutral(cell)
  spin = spin_setup(cell, settings)
  _require_features(settings, toolchain)
  functional = functionals.PSEUDO_FUNCTIONAL
  quality = pseudo.effective_quality(settings.family, settings.dataset_quality)
  upf = pseudos.ensure(cell.elements, functional, settings.family, on_output, should_stop,
                       quality=quality)
  recipes = "; ".join("%s %s" % (e, r) for e, r in
                      ((e, pseudos.recipe(e, functional, settings.family, quality))
                       for e in cell.elements) if r)
  settings = resolve_cutoffs(settings, list(upf.values()),
                             qe_input.minimum_ecutrho(cell, reflections))

  os.makedirs(work_dir, exist_ok=True)
  current = snapshot(cell, settings, spin.description)
  reason = restart_verdict(_load_snapshot(work_dir), current)
  if reason is None and not _has_qe_restart(work_dir):
    reason = "no restart data from the previous cycle"
  if reason is not None:
    _discard_restart_data(work_dir)
  _save_snapshot(work_dir, current)
  restart_qe = reason is None

  pseudo_names = _stage(work_dir, upf)
  z_valence = ({e: pseudo.z_valence(p) for e, p in upf.items()}
               if spin.site_moments else None)
  companions = None
  if settings.family != "paw":
    companions = _stage(work_dir, {e: pseudos.companion(e, functional, settings.family, quality)
                                   for e in cell.elements})

  table = name + ".tscb"
  adp_file = None
  if settings.partition == "dsds":
    adp_file = ADP_FILE
    _write(work_dir, ADP_FILE, qe_input.dsds_adp_text(cell))
  _write(work_dir, PW_INPUT,
         qe_input.pw_input(cell, pseudo_names, settings, restart_qe, spin, z_valence))
  _write(work_dir, "xharpy.in",
         qe_input.xharpy_input(cell, settings, HKL_FILE, table, STATE_FILE, companions,
                               adp_file, spin))
  _write(work_dir, HKL_FILE, qe_input.hkl_text(reflections))
  table_path = os.path.join(work_dir, table)
  if os.path.exists(table_path):
    os.remove(table_path)

  if on_output:
    on_output("XHARPy-QE: %d atoms in the cell, %d reflections, %s on %s %s datasets, "
              "%s partition, cutoffs %.0f/%.0f Ry, %s, %d thread(s)%s\n"
              % (len(cell.atoms), len(reflections), settings.functional,
                 functional.upper(), settings.family.upper(), settings.partition,
                 settings.ecutwfc, settings.ecutrho,
                 spin.description, settings.thread_count,
                 "; restarting from the previous cycle" if restart_qe
                 else "; starting from scratch: " + reason))
    if recipes:
      on_output("XHARPy-QE: atomic dataset recipes (%s): %s\n" % (quality, recipes))
  log = os.path.join(work_dir, name + ".xhqe.log")

  def run():
    process.run([toolchain.qe, "-in", PW_INPUT], cwd=work_dir, log_path=log,
                env={"OMP_NUM_THREADS": str(settings.thread_count)},
                on_output=on_output, should_stop=should_stop)

  try:
    run()
  except process.ProcessFailed as e:
    _check_functional(log, settings)
    if not restart_qe:
      raise CalculationError(str(e))
    if on_output:
      on_output("XHARPy-QE: the restarted run failed; repeating it from scratch.\n")
    _discard_restart_data(work_dir)
    _write(work_dir, PW_INPUT,
           qe_input.pw_input(cell, pseudo_names, settings, False, spin, z_valence))
    try:
      run()
    except process.ProcessFailed as e:
      _check_functional(log, settings)
      raise CalculationError(str(e))
  _check_functional(log, settings)
  if not os.path.isfile(table_path):
    raise CalculationError("xharpy-qe.x finished without writing %s; see %s" % (table, log))
  return Result(table_path, table_path + ".model.json", log, settings, spin.tot_magnetization,
                spin.description, recipes)
