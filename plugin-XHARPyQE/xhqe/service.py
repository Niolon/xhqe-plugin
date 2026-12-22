"""The plugin's use cases, bound to Olex2 parameters and folders.

Parameters live in snum.xharpyqe (per structure) and user.xharpyqe (per
user); see xharpyqe.phil. Nothing here knows about NoSpherA2.
"""
from __future__ import annotations

import datetime
import os
import shutil
import sys
from typing import Optional

from olexFunctions import OV

from . import binaries, calculation, olex_model, refine_details, settings as settings_mod, spin
from .pseudo import PseudoLibrary, PseudoError


def refine_details_path(table: str) -> str:
  """The record that describes how a table was computed, for the CIF."""
  return table + ".xhqe.json"

KNOWN_ERRORS = (settings_mod.SettingsError, olex_model.StructureError,
                calculation.CalculationError, PseudoError, binaries.InstallError)


def _print(text: str) -> None:
  sys.stdout.write(text)
  try:
    sys.stdout.flush()
  except Exception:
    pass


def _requested_charge() -> int:
  """The Charge field of the NoSpherA2 panel, which also drives this calculation."""
  try:
    from variableFunctions import nsa2_get_param
    value = nsa2_get_param("charge", 0)
  except ImportError:
    value = OV.GetParam("snum.NoSpherA2.charge", 0)
  try:
    return int(float(str(value or 0).strip() or 0))
  except ValueError:
    return 0


def _requested_multiplicity() -> int:
  """The Multiplicity field of the NoSpherA2 panel (checked against the Spin setting)."""
  try:
    from variableFunctions import nsa2_get_param
    value = nsa2_get_param("multiplicity", 1)
  except ImportError:
    value = OV.GetParam("snum.NoSpherA2.multiplicity", 1)
  return spin.parse_multiplicity(value)


def _modulation_vector() -> str:
  """The q vector of a modulated structure (Olex2's spy.modulation), '' if none."""
  try:
    import Modulation
    return str(Modulation.store.get("q") or "").strip()
  except Exception:
    return ""


def _should_stop() -> bool:
  return bool(OV.GetVar("stop_current_process", False))


class Service:
  def __init__(self):
    self.data_root = os.path.join(OV.DataDir(), "XHARPyQE")
    self.install_root = os.path.join(self.data_root, "xharpy-qe")

  # -- configuration ---------------------------------------------------------

  def settings(self) -> settings_mod.CalculationSettings:
    return settings_mod.from_params(lambda key, default: OV.GetParam("snum.xharpyqe." + key, default))

  def toolchain(self):
    override = str(OV.GetParam("user.xharpyqe.package_dir", "") or "").strip()
    return binaries.find_toolchain(self.install_root, override)

  def pseudo_library(self, toolchain) -> PseudoLibrary:
    root = str(OV.GetParam("user.xharpyqe.pseudo_dir", "") or "").strip()
    return PseudoLibrary(root or os.path.join(self.data_root, "pseudo"),
                         {"nc": toolchain.oncvpsp, "uspp": toolchain.pslibrary,
                          "paw": toolchain.pslibrary})

  def is_installed(self) -> bool:
    return self.toolchain() is not None

  # -- use cases -------------------------------------------------------------

  def compute_table(self) -> str:
    """Compute <name>.tscb for the loaded structure; return its path in the structure folder."""
    toolchain = self.toolchain()
    if toolchain is None:
      raise binaries.InstallError("XHARPy-QE executables are not installed; run spy.XHARPyQE.install()")
    settings = self.settings()
    q = _modulation_vector()
    if q:
      raise olex_model.StructureError(
        "This structure has a modulation vector (q = %s). XHARPy-QE computes ordinary tables "
        "only, not the satellite table (.tscm) a modulated refinement needs; use another "
        "NoSpherA2 source or remove q." % q)
    cell, reflections = olex_model.current_structure(settings.d_min_margin)
    calculation.require_neutral(cell, _requested_charge())
    conflict = spin.multiplicity_conflict(settings.spin_mode, settings.unpaired_electrons,
                                          _requested_multiplicity())
    if conflict:
      raise calculation.CalculationError(conflict)
    name = OV.FileName()
    work_dir = os.path.join(OV.FilePath(), "olex2", "XHARPyQE")
    result = calculation.compute(cell, reflections, settings, toolchain,
                                 self.pseudo_library(toolchain), work_dir, name,
                                 on_output=_print, should_stop=_should_stop)
    target = os.path.join(OV.FilePath(), os.path.basename(result.table))
    shutil.copyfile(result.table, target)
    if os.path.isfile(result.metadata):
      shutil.copyfile(result.metadata, target + ".model.json")
    run = refine_details.record(result.settings, toolchain.name, datetime.datetime.now(), target,
                                result.unpaired, result.spin, result.recipes)
    refine_details.save(refine_details_path(target), run)
    report = os.path.join(OV.FilePath(), "%s_XHARPy-QE_citations.txt" % name)
    with open(report, "w", encoding="utf-8") as f:
      f.write(refine_details.report(run, name))
    _print("XHARPy-QE: wrote %s\n" % target)
    _print("XHARPy-QE: methods text and references (plain text and BibTeX) for this "
           "calculation: %s\n" % report)
    return target

  def table_record(self, table: str) -> Optional[dict]:
    """How a table was computed, if this plugin computed it: from the record
    beside it while that still describes it, else from the table's own header
    (a table switched back from NoSpherA2's history has no record beside it)."""
    path = refine_details_path(table)
    if os.path.isfile(path):
      data = refine_details.load(path)
      if refine_details.describes(data, table):
        return data
    if not os.path.isfile(table):
      return None
    try:
      from tsc_scatterer_resync import read_header_lines
    except ImportError:
      return None   # an older Olex2 without the header reader: the record only
    return refine_details.from_header(read_header_lines(table)) or None

  def refine_details(self, table: str) -> Optional[str]:
    """_olex2_refine_details text for a table this plugin computed, else None."""
    data = self.table_record(table)
    return refine_details.text(data) if data else None

  def install(self, source: str = "") -> str:
    """Install from a release package (.zip/.tar.gz), an unpacked package folder,
    or, without `source`, the latest GitHub release."""
    source = source.strip().strip('"')
    if not source:
      repo = str(OV.GetParam("user.xharpyqe.release_repo", "Niolon/xharpyqe"))
      _print("Downloading the latest XHARPy-QE release from github.com/%s ...\n" % repo)
      found = binaries.install_latest(repo, self.install_root, _progress())
    elif os.path.isdir(source):
      package = binaries.toolchain_at(source)
      if package is None:
        raise binaries.InstallError("No XHARPy-QE package in " + source)
      target = os.path.join(self.install_root, package.name)
      if os.path.abspath(package.root) != os.path.abspath(target):
        shutil.rmtree(target, ignore_errors=True)
        shutil.copytree(package.root, target)
      found = binaries.activate(self.install_root, target)
    else:
      found = binaries.unpack(source, self.install_root)
    _print("XHARPy-QE %s installed in %s\n" % (found.name, found.root))
    return found.root

  def status(self) -> str:
    toolchain = self.toolchain()
    lines = ["XHARPy-QE plugin data: " + self.data_root]
    if toolchain is None:
      lines.append("Executables: not installed; run spy.XHARPyQE.install()")
    else:
      lines.append("Executables: %s (%s)" % (toolchain.name, toolchain.root))
      lines.append("Atomic datasets: " + self.pseudo_library(toolchain).root)
    try:
      lines += ["Settings:"] + ["  " + line for line in settings_mod.describe(self.settings())]
    except settings_mod.SettingsError as e:
      lines.append("Settings: invalid (%s)" % e)
    return "\n".join(lines)


def _progress():
  state = {"last": -1}

  def report(done: int, total: int) -> None:
    if total:
      pct = int(100 * done / total) // 10 * 10
      if pct != state["last"]:
        state["last"] = pct
        _print("  %d%%\n" % pct)
  return report
