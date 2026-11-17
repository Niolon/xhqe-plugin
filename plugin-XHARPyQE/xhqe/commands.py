"""spy.XHARPyQE.* commands for the Olex2 command line and HTML."""
from __future__ import annotations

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

  for function in (tsc, install, status, set_family):
    OV.registerFunction(function, False, NAMESPACE)
