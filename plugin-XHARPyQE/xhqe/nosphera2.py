"""Offer XHARPy-QE as a NoSpherA2 table source.

NoSpherA2 has no registry for sources, so five of its entry points are
wrapped; each wrapper handles the XHARPy-QE case and passes every other call
through unchanged:

  NoSpherA2_instance.launch   called by the HAR loop (CctbxLib/aaff.py) and the Update button
  get_sources_string          items of the source drop-down
  change_tsc_generator        on selection; "Get XHARPy-QE" installs the executables
  make_NSA2_GUI               the settings block under the drop-down
  aaff.get_refinement_details _olex2_refine_details in the CIF, for XHARPy-QE tables

Olex2 imports plugins before NoSpherA2, so attach() defers the patch until
NoSpherA2.NoSpherA2 has been imported. NoSpherA2's files are not modified.
"""
from __future__ import annotations

import importlib.abc
import importlib.util
import sys

import olex
import olx
from olexFunctions import OV

SOURCE = "XHARPy-QE"
GET_SOURCE = "Get XHARPy-QE"
MODULE = "NoSpherA2.NoSpherA2"
NAMESPACE = "NoSpherA2"
_WFN_HEADER = " -- From Wavefunction File -- "


def _selected() -> str:
  return str(OV.GetParam("snum.NoSpherA2.source", "")).strip()


def _register(function, name: str) -> None:
  function.__name__ = name
  OV.registerFunction(function, False, NAMESPACE)


def _archive_previous():
  """Move the previous run's files (table, .wfnlog, wavefunction) into
  olex2/NoSpherA2_history, as NoSpherA2's own launch does before every
  calculation. The wrapper bypasses that launch: without this an ORCA table
  was simply overwritten by the XHARPy-QE one (2026-11-16) and its .gbw and
  .wfnlog were left beside the new table. Returns the history folder or None."""
  if str(OV.GetParam("snum.NoSpherA2.no_backup", False)).lower() in ("true", "1"):
    return None
  try:
    import nsa2_runs   # NoSpherA2/NSA2Folder, on sys.path once NoSpherA2 is imported
  except ImportError as e:
    print("XHARPy-QE: the previous NoSpherA2 run could not be archived (%s); "
          "it will be overwritten" % e)
    return None
  return nsa2_runs.archive_top(OV.FilePath(), OV.FileName())


def _restore_previous(folder) -> None:
  """After a failed calculation: the archived run back in place (copies; the
  history keeps its record), as NoSpherA2 does when a run fails."""
  if not folder:
    return
  import os
  import shutil
  import nsa2_runs
  name = OV.FileName()
  for f in os.listdir(folder):
    if nsa2_runs.belongs(f, name):
      dst = os.path.join(OV.FilePath(), f)
      if not os.path.exists(dst):
        shutil.copy2(os.path.join(folder, f), dst)


def _adopt(service, table: str) -> None:
  """Hand a freshly computed table to NoSpherA2 the way its own generators do:
  NSA2_ header lines (source, origin, date, model fingerprint and the
  XHARPy-QE settings) written into the table, then nsa2_adopt_tsc_file for
  the stored hash and origin. Without the header, NoSpherA2's runs block, the
  calculation log and the CIF only see a table of unknown origin."""
  import os
  from . import refine_details
  from .service import refine_details_path
  name = os.path.basename(table)
  data = service.table_record(table)
  origin = SOURCE + (" %s" % data["package"] if data else "")
  try:
    from utilities import nsa2_model_fingerprint, nsa2_adopt_tsc_file
    from tsc_scatterer_resync import write_header_lines
  except ImportError as e:
    print("XHARPy-QE: NoSpherA2 does not take the table's origin (%s)" % e)
    OV.SetParam("snum.NoSpherA2.file", name)
    return
  lines = ["NSA2_source: %s" % SOURCE, "NSA2_origin: %s" % origin,
           "NSA2_date: %s" % (data or {}).get("date", "").replace(" ", "_")]
  lines += ["NSA2_%s: %s" % (k, v) for k, v in nsa2_model_fingerprint().items()
            if v is not None and str(v).strip()]
  if data:
    lines += refine_details.header_lines(data)
  try:
    write_header_lines(table, lines)
    if data:
      refine_details.save(refine_details_path(table), refine_details.rehash(data, table))
  except (IOError, OSError) as e:
    print("XHARPy-QE: could not record the settings in %s (%s)" % (name, e))
  # the labels are XHARPy-QE's own and already match the model
  nsa2_adopt_tsc_file(name, origin=origin, normalise=False)


def _patch(module, service) -> None:
  instance = module.NoSpherA2_instance
  if getattr(instance, "_xhqe_attached", False):
    return
  from . import gui
  from .service import KNOWN_ERRORS

  original_launch = instance.launch
  original_sources = module.get_sources_string
  original_change = module.change_tsc_generator
  original_gui = module.make_NSA2_GUI

  def launch(*args, **kwds):
    if _selected() != SOURCE:
      return original_launch(*args, **kwds)
    OV.SetVar("NoSpherA2-Error", "None")
    archived = _archive_previous()
    try:
      table = service.compute_table()
    except KNOWN_ERRORS as e:
      _restore_previous(archived)
      print("XHARPy-QE: %s" % e)
      OV.SetVar("NoSpherA2-Error", "XHARPy-QE: %s" % e)
      return False
    except Exception:
      _restore_previous(archived)
      raise
    _adopt(service, table)
    return True

  def get_sources_string(*args, **kwds):
    items = original_sources(*args, **kwds)
    entry = "  " + (SOURCE if service.is_installed() else GET_SOURCE)
    if _WFN_HEADER in items:
      return items.replace(_WFN_HEADER, entry + ";" + _WFN_HEADER, 1)
    return items.rstrip(";") + ";" + entry

  def change_tsc_generator(value, *args, **kwds):
    if str(value).strip() != GET_SOURCE:
      return original_change(value, *args, **kwds)
    answer = olx.Alert("XHARPy-QE", "Download and install the XHARPy-QE executables now?\n"
                       "They are placed in your Olex2 user data folder.", "YN", False)
    if answer != "Y":
      return
    try:
      service.install()
    except KNOWN_ERRORS as e:
      print("XHARPy-QE: %s" % e)
      return
    OV.SetParam("snum.NoSpherA2.source", "  " + SOURCE)
    olex.m("html.Update()")

  def make_NSA2_GUI(method, *args, **kwds):
    if str(method).strip() == SOURCE:
      return gui.settings_block()
    if str(method).strip() == GET_SOURCE:
      return gui.install_block()
    return original_gui(method, *args, **kwds)

  _patch_refine_details(service)
  _patch_quick_buttons()
  instance.launch = launch
  module.get_sources_string = get_sources_string
  module.change_tsc_generator = change_tsc_generator
  module.make_NSA2_GUI = make_NSA2_GUI
  _register(launch, "launch")
  _register(get_sources_string, "get_sources_string")
  _register(change_tsc_generator, "change_tsc_generator")
  _register(make_NSA2_GUI, "make_NSA2_GUI")
  instance._xhqe_attached = True


def _patch_refine_details(service) -> None:
  """Describe XHARPy-QE tables correctly in the CIF.

  CctbxLib/refinement.py calls aaff.get_refinement_details(cif_block, acta)
  through the module, so replacing the module attribute is enough. NoSpherA2's
  own version still runs first (it removes the IAM scattering factors for
  ACTA); only _olex2_refine_details is then replaced, and only for a table
  that XHARPy-QE computed.
  """
  import os
  import aaff
  if getattr(aaff.get_refinement_details, "_xhqe", False):
    return
  original = aaff.get_refinement_details

  def get_refinement_details(cif_block, acta_stuff, *args, **kwds):
    result = original(cif_block, acta_stuff, *args, **kwds)
    try:
      table = os.path.join(OV.FilePath(), str(OV.GetParam("snum.NoSpherA2.file", "")).strip())
      details = service.refine_details(table)
      if details:
        cif_block["_olex2_refine_details"] = details
    except Exception as e:
      print("XHARPy-QE: kept NoSpherA2's refinement details (%s)" % e)
    return result

  get_refinement_details._xhqe = True
  aaff.get_refinement_details = get_refinement_details


# NoSpherA2's Test / Work / Final buttons (spy.NoSpherA2.<kind>_<level>) set
# basis and method for the molecular sources; with XHARPy-QE selected they also
# set its Accuracy.
QUICK_ACCURACY = {"min": "test", "small": "work", "final": "publish"}


# NoSpherA2's helpers load twice, as 'utilities' (NoSpherA2.py) and as
# 'NoSpherA2.utilities' (the package, aaff, cif_references); each import registers
# the buttons again, so both copies are wrapped, the second when it loads.
UTILITY_MODULES = ("utilities", "NoSpherA2.utilities")


def _patch_quick_buttons() -> None:
  for name in UTILITY_MODULES:
    module = sys.modules.get(name)
    if module is not None and hasattr(module, "org_min"):
      _wrap_quick_buttons(module)
    elif not any(isinstance(f, _AfterImport) and f.fullname == name for f in sys.meta_path):
      sys.meta_path.insert(0, _AfterImport(name, _wrap_quick_buttons))


def _wrap_quick_buttons(utilities) -> None:
  for kind in ("org", "light", "heavy"):
    for level, accuracy in QUICK_ACCURACY.items():
      name = "%s_%s" % (kind, level)
      original = getattr(utilities, name, None)
      if original is None or getattr(original, "_xhqe", False):
        continue

      def quick(*args, _original=original, _accuracy=accuracy, **kwds):
        if _selected() == SOURCE:
          OV.SetParam("snum.xharpyqe.accuracy_mode", _accuracy)
        return _original(*args, **kwds)

      quick._xhqe = True
      setattr(utilities, name, quick)
      _register(quick, name)


def _safe_patch(module, service) -> None:
  try:
    _patch(module, service)
  except Exception as e:
    # Never take NoSpherA2 down with us; spy.XHARPyQE.tsc still works without the bridge.
    print("XHARPy-QE: could not attach to NoSpherA2 (%s)" % e)


class _AfterImport(importlib.abc.MetaPathFinder, importlib.abc.Loader):
  """Calls `callback(module)` right after the module `fullname` finishes importing."""

  def __init__(self, fullname, callback):
    self.fullname = fullname
    self.callback = callback
    self.loader = None

  def find_spec(self, fullname, path, target=None):
    if fullname != self.fullname or self.loader is not None:
      return None
    sys.meta_path.remove(self)
    spec = importlib.util.find_spec(fullname)
    if spec is None or spec.loader is None:
      return None
    self.loader = spec.loader
    spec.loader = self
    return spec

  def create_module(self, spec):
    return self.loader.create_module(spec)

  def exec_module(self, module):
    self.loader.exec_module(module)
    try:
      self.callback(module)
    except Exception as e:
      # never break the import of NoSpherA2's own modules
      print("XHARPy-QE: could not attach to %s (%s)" % (self.fullname, e))


def attach(service) -> None:
  module = sys.modules.get(MODULE)
  if module is not None and hasattr(module, "NoSpherA2_instance"):
    _safe_patch(module, service)
  elif not any(isinstance(f, _AfterImport) and f.fullname == MODULE for f in sys.meta_path):
    sys.meta_path.insert(0, _AfterImport(MODULE, lambda m: _safe_patch(m, service)))
