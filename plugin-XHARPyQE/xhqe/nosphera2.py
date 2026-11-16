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
    try:
      table = service.compute_table()
    except KNOWN_ERRORS as e:
      print("XHARPy-QE: %s" % e)
      OV.SetVar("NoSpherA2-Error", "XHARPy-QE: %s" % e)
      return False
    OV.SetParam("snum.NoSpherA2.file", table.replace("\\", "/").split("/")[-1])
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


def _safe_patch(module, service) -> None:
  try:
    _patch(module, service)
  except Exception as e:
    # Never take NoSpherA2 down with us; spy.XHARPyQE.tsc still works without the bridge.
    print("XHARPy-QE: could not attach to NoSpherA2 (%s)" % e)


class _PatchAfterImport(importlib.abc.MetaPathFinder, importlib.abc.Loader):
  """Runs the patch right after NoSpherA2.NoSpherA2 finishes importing."""

  def __init__(self, service):
    self.service = service
    self.loader = None

  def find_spec(self, fullname, path, target=None):
    if fullname != MODULE or self.loader is not None:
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
    _safe_patch(module, self.service)


def attach(service) -> None:
  module = sys.modules.get(MODULE)
  if module is not None and hasattr(module, "NoSpherA2_instance"):
    _safe_patch(module, service)
  elif not any(isinstance(f, _PatchAfterImport) for f in sys.meta_path):
    sys.meta_path.insert(0, _PatchAfterImport(service))
