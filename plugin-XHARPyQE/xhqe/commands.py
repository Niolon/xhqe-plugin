"""spy.XHARPyQE.* commands for the Olex2 command line and HTML."""
from __future__ import annotations

import re

from olexFunctions import OV

from . import functionals
from .service import KNOWN_ERRORS, Service

NAMESPACE = "XHARPyQE"


def register(service: Service) -> None:
  def tsc():
    """Compute <name>.tscb for the loaded structure and select it in NoSpherA2."""
    from .nosphera2 import _adopt, _archive_previous, _restore_previous
    archived = _archive_previous()
    try:
      table = service.compute_table()
    except KNOWN_ERRORS as e:
      _restore_previous(archived)
      print("XHARPy-QE: %s" % e)
      return
    except Exception:
      _restore_previous(archived)
      raise
    _adopt(service, table)
    OV.SetParam("snum.NoSpherA2.source", "  " + table.replace("\\", "/").split("/")[-1])

  def install(source=""):
    """Install executables: no argument = latest GitHub release; or a .zip / unpacked folder."""
    try:
      service.install(source)
    except KNOWN_ERRORS as e:
      print("XHARPy-QE: %s" % e)

  def status():
    print(service.status())

  def symops():
    """List the independent symmetry elements, numbered as spin_flip_ops takes them."""
    from . import olex_model, spin
    try:
      cell = olex_model.current_cell()
      moments = spin.parse_site_moments(OV.GetParam("snum.xharpyqe.site_moments", ""), cell.labels)
    except KNOWN_ERRORS + (spin.SpinError,) as e:
      print("XHARPy-QE: %s" % e)
      return
    print("XHARPy-QE: independent symmetry elements (%d of %d operations):"
          % (len(spin.generators(cell)), len(cell.operations)))
    for i, e in enumerate(spin.elements(cell, moments), start=1):
      print("  %2d  %-8s %-24s %s" % (i, e.symbol, e.label, "" if e.available else e.reason))

  def set_moment(label, value):
    """Starting moment of one atom in snum.xharpyqe.site_moments (0 or blank removes it)."""
    from . import spin
    text = str(OV.GetParam("snum.xharpyqe.site_moments", "") or "")
    tokens = [t for t in re.split(r"[\s,;=:]+", text.strip()) if t]
    pairs = [(l, m) for l, m in zip(tokens[::2], tokens[1::2]) if l.lower() != str(label).lower()]
    value = str(value).strip()
    try:
      if value and float(value) != 0.0:
        pairs.append((str(label), "%g" % float(value)))
    except ValueError:
      print("XHARPy-QE: %r is not a number (unpaired electrons of %s)" % (value, label))
      return
    OV.SetParam("snum.xharpyqe.site_moments", " ".join("%s %s" % p for p in pairs))

  def set_reversing(number, state):
    """Mark independent symmetry element `number` (1-based, as symops() lists them)
    as reversing the site moments, or not. Stored as its x,y,z string."""
    from . import olex_model, spin
    try:
      cell = olex_model.current_cell()
      xyz = spin._normalise_xyz(cell.operation_labels[spin.generators(cell)[int(number) - 1]])
    except (KNOWN_ERRORS + (ValueError, IndexError)) as e:
      print("XHARPy-QE: cannot set symmetry element %s (%s)" % (number, e))
      return
    chosen = [spin._normalise_xyz(t) for t in
              str(OV.GetParam("snum.xharpyqe.spin_flip_ops", "") or "").split(";") if t.strip()]
    chosen = [t for t in chosen if t != xyz]
    if str(state).strip().lower() in ("true", "1"):
      chosen.append(xyz)
    OV.SetParam("snum.xharpyqe.spin_flip_ops", "; ".join(chosen))

  def set_family(family):
    """Select a pseudopotential type and keep the functional compatible with it."""
    family = str(family).strip()
    OV.SetParam("snum.xharpyqe.family", family)
    current = str(OV.GetParam("snum.xharpyqe.functional", functionals.DEFAULT))
    chosen = functionals.compatible(current, family)
    if chosen != current:
      OV.SetParam("snum.xharpyqe.functional", chosen)
      print("XHARPy-QE: %s requires norm-conserving pseudopotentials; switched to %s."
            % (functionals.get(current).label, functionals.get(chosen).label))

  for function in (tsc, install, status, symops, set_moment, set_reversing, set_family):
    OV.registerFunction(function, False, NAMESPACE)
