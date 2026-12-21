"""HTML for the settings block NoSpherA2 shows under its source drop-down.

Order follows the dependencies: atomic datasets and functional, then the
SCF options, then partitioning, then cycling. Two label/field pairs per row
keep it inside the panel width. Each row's info button opens a help text held
in an Olex2 variable (set here on every render). The block is regenerated on
every html.Update, so state-dependent details are decided here.
"""
from __future__ import annotations

import htmlTools
import hybrid_GUI as ui
from olexFunctions import OV

from . import functionals
from .settings import ACCURACY_CHOICES, FAMILY_CHOICES, PARTITION_CHOICES

LABEL = 22   # % of the row for a label
FIELD = 28   # % of the row for its field

HELP = {
  "Atomic-Datasets": (
    "Atomic datasets describe each element's core region in the plane-wave "
    "calculation: Ultrasoft and Norm-conserving pseudopotentials, or PAW "
    "datasets, which reconstruct the all-electron wavefunction. Ultrasoft "
    "(PSLibrary) and Norm-conserving (ONCV, SPMS recipes) use a matched "
    "all-electron reconstruction for the form factors.\n\n"
    "The datasets are generated with PBE on first use and cached in the Olex2 "
    "data folder.\n\n"
    "The functional list depends on the datasets: R2SCAN is a meta-GGA and "
    "requires norm-conserving pseudopotentials. Functionals are sorted by their "
    "performance in the XHARPy-QE functional benchmark, best first. The SCF uses "
    "the selected functional on top of the PBE datasets."),
  "Cutoffs": (
    "The plane-wave cutoffs set the size of the basis. Use recommended takes the "
    "largest cutoffs suggested by the "
    "atomic datasets of the elements in the structure. Norm-conserving: the "
    "wavefunction cutoff converged to 1e-4 Ha per electron in the ONCV tests, "
    "with a density cutoff of 4 x the wavefunction cutoff.\n\n"
    "The density cutoff is raised automatically when the FFT grid cannot resolve "
    "the highest Miller index of the data. Untick to enter both cutoffs (in Ry) "
    "yourself; they are then checked against the data resolution."),
  "SCF-Options": (
    "k-points: 'gamma' runs at the Gamma point only, which suits most molecular "
    "crystals. Give three integers, such as 2 2 1, for a Monkhorst-Pack grid in "
    "small cells.\n\n"
    "Threads: OpenMP threads used by xharpy-qe.x.\n\n"
    "Each HAR cycle starts from the density, wavefunctions and partition of the "
    "previous cycle when the model only moved a little: same settings, same atoms "
    "and element types, same cell, and no atom moved by more than 0.3 A. "
    "Otherwise it starts from scratch, and the console says why. A restarted run "
    "that fails is repeated from scratch automatically."),
  "Partition": (
    "Hirshfeld: stockholder partitioning with spherical pro-atoms. With PAW "
    "datasets these are all-electron valence atoms and the one-centre "
    "corrections are partitioned on atom-centred grids, so the result does not "
    "depend on the density cutoff.\n"
    "MBIS: minimal basis iterative stockholder.\n"
    "EMBIS: ellipsoidal MBIS on the all-electron density (PAW only).\n"
    "Fixed-core EMBIS: EMBIS on the valence density with an analytic frozen core.\n"
    "DSDS: each atom in a fixed centred Gaussian/Slater spherical-harmonic basis, "
    "fitted over the requested reflections. The fit is weighted in reciprocal space "
    "with U_iso (U_eq for anisotropic atoms) of every atom in the current model.\n\n"
    "Accuracy sets the convergence of the MBIS/EMBIS fit and the angular grid of "
    "the one-centre corrections: Test for quick checks, Work for the refinement "
    "cycles, Publish for the final cycles."),
  "Iterative-HAR": (
    "Iterative repeats table calculation and refinement until the model "
    "converges; Max Cycles limits the number of cycles. Both are NoSpherA2 "
    "settings shared with the other table sources.\n\n"
    "Without Iterative, Update .tscb computes one table for the current model."),
  "Diagnostics": (
    "Diagnostics output writes detailed diagnostics, XH_* markers and internal "
    "timings to the XHARPy-QE log in the olex2/XHARPyQE folder next to the "
    "structure. Without it the log keeps a short summary per stage.\n\n"
    "Status prints the installed XHARPy-QE version, the data folders and the "
    "current settings."),
}


def _help_var(key: str) -> str:
  return "XHQE_HELP_" + key.upper().replace("-", "_")


def _begin(help_key: str) -> str:
  """A settings row whose info button opens HELP[help_key]."""
  button = htmlTools.MakeHoverButton(
    "btn-info@XHQE_%s" % help_key,
    "spy.make_help_box -name='%s' -popout='False' -helpTxt='%s'" % (help_key, _help_var(help_key)))
  return '''<tr ALIGN='left' NAME='SNUM_REFINEMENT_NSFF' width='100%%'>
  <td valign='top' width="$GetVar(HtmlTableFirstcolWidth)" align='center' bgcolor="$GetVar(HtmlTableFirstcolColour)">
  %s
  </td>
  <td colspan="1">
    <table border="0" width="100%%" cellpadding="1" cellspacing="1">
      <tr>''' % button


def _row(help_key: str, *cells: str) -> str:
  return _begin(help_key) + "".join(cells) + ui.end_line()


def _get(key: str) -> str:
  return "spy.GetParam('snum.xharpyqe.%s')" % key


def _set(key: str) -> str:
  return "spy.SetParam('snum.xharpyqe.%s', html.GetValue('~name~'))" % key


def _items(choices) -> str:
  return "'%s'" % ";".join("%s<-%s" % (label, value) for value, label in choices)


def _combo(key: str, label: str, choices, onchange: str = "") -> str:
  return ui.labeled_combo("XHQE_" + key, label, _items(choices), _get(key), onchange or _set(key),
                          width_label=LABEL, width_combo=FIELD)


def _text(key: str, label: str, disabled: bool = False) -> str:
  box = ui.textbox("XHQE_" + key, _get(key), _set(key))
  if disabled:
    box = box.replace('disabled="false"', 'disabled="true"')
  return '''
  <td width="%d%%" align="left"><b>%s </b></td>
  <td width="%d%%" align="left">%s</td>''' % (LABEL, label, FIELD, box)


def _check(key: str, label: str, refresh: bool = False, width: int = 2 * (LABEL + FIELD)) -> str:
  update = " >> html.Update()" if refresh else ""
  return ui.labeled_checkbox("XHQE_" + key, label, _get(key),
                             "spy.SetParam('snum.xharpyqe.%s', True)%s" % (key, update),
                             "spy.SetParam('snum.xharpyqe.%s', False)%s" % (key, update),
                             width=width)


def _caption(text: str) -> str:
  """A plain label cell, styled like the labels of the input fields."""
  return '\n  <td width="%d%%" align="left"><b>%s </b></td>' % (LABEL, text)


# NoSpherA2 parameters. Newer Olex2 reads/writes them through nsa2_get_param /
# nsa2_set_param (which also keep them in the structure header); older Olex2
# only has plain snum.NoSpherA2.* parameters.
try:
  from variableFunctions import nsa2_get_param as _nsa2_get
except ImportError:
  _nsa2_get = None


def _nsa2_value(key: str, default=None):
  if _nsa2_get is not None:
    return _nsa2_get(key, default)
  return OV.GetParam("snum.NoSpherA2." + key, default)


def _nsa2_getter(key: str) -> str:
  if _nsa2_get is not None:
    return "spy.nsa2_get_param('%s')" % key
  return "spy.GetParam('snum.NoSpherA2.%s')" % key


def _nsa2_setter(key: str, value: str) -> str:
  if _nsa2_get is not None:
    return "spy.nsa2_set_param('%s', %s)" % (key, value)
  return "spy.SetParam('snum.NoSpherA2.%s', %s)" % (key, value)


def _iterative_checkbox() -> str:
  """NoSpherA2's Iterative switch (same control name and parameter as its own GUI)."""
  return ui.labeled_checkbox("NoSpherA2_Iterative@refine", "Iterative",
                             _nsa2_getter("full_HAR"),
                             _nsa2_setter("full_HAR", "'True'") + " >> html.Update()",
                             _nsa2_setter("full_HAR", "'False'") + " >> html.Update()",
                             width=LABEL + FIELD - 1)


def _cycles_spin() -> str:
  """NoSpherA2's HAR cycle limit (same control name and parameter as its own GUI)."""
  return ui.labeled_spin("NoSpherA2_Max_HAR_Cycles@refine", "Max Cycles",
                         _nsa2_getter("Max_HAR_Cycles"),
                         _nsa2_setter("Max_HAR_Cycles", "html.GetValue('~name~')"),
                         width_label=LABEL, width_spinbox=FIELD, min_value=1, max_value=100)


def settings_block() -> str:
  for key, text in HELP.items():
    OV.SetVar(_help_var(key), text)
  family = str(OV.GetParam("snum.xharpyqe.family", "nc"))
  recommended = bool(OV.GetParam("snum.xharpyqe.recommended_cutoffs", True))
  iterative = str(_nsa2_value("full_HAR", False)).lower() == "true"
  usable = [(f.name, f.label) for f in functionals.for_family(family)]
  # The HAR loop is NoSpherA2's: reuse its Iterative / Max Cycles controls and parameters.
  cycling = _cycles_spin() if iterative else ui.button(
    "XHQE_Update", "Update .tscb", "spy.NoSpherA2.launch() >> html.Update()",
    width=LABEL + FIELD, hint="Compute a new table for the current model")
  return (
    _row("Atomic-Datasets",
         _combo("family", "Atomic datasets", FAMILY_CHOICES,
                "spy.XHARPyQE.set_family(html.GetValue('~name~')) >> html.Update()"),
         _combo("functional", "Functional", usable))
    + _row("Cutoffs",
           _caption("Cutoffs/Basis"),
           _check("recommended_cutoffs", "Use recommended", refresh=True,
                  width=2 * (LABEL + FIELD) - LABEL))
    + _row("Cutoffs",
           _text("ecutwfc", "Wavefunction (Ry)", disabled=recommended),
           _text("ecutrho", "Density (Ry)", disabled=recommended))
    + _row("SCF-Options", _text("kpoints", "k-points"), _text("threads", "Threads"))
    + _row("Partition",
           _combo("partition", "Partition", PARTITION_CHOICES),
           _combo("accuracy_mode", "Accuracy", ACCURACY_CHOICES))
    + _row("Iterative-HAR", _iterative_checkbox(), cycling)
    + _row("Diagnostics",
           ui.labeled_checkbox("XHQE_diagnostics", "Diagnostics output", _get("diagnostics"),
                               "spy.SetParam('snum.xharpyqe.diagnostics', True)",
                               "spy.SetParam('snum.xharpyqe.diagnostics', False)",
                               width=LABEL + FIELD),
           ui.button("XHQE_Status", "Status", "spy.XHARPyQE.status()", width=LABEL + FIELD,
                     hint="Show the installation and the current settings"))
  )


def install_block() -> str:
  OV.SetVar(_help_var("Install"),
            "The XHARPy-QE executables are not installed. Install downloads the latest "
            "release for this platform into the Olex2 data folder. To install from a "
            "downloaded package instead, run spy.XHARPyQE.install(path to zip or folder).")
  return _row("Install",
              "<td width='70%'>The XHARPy-QE executables are not installed.</td>",
              ui.button("XHQE_Install", "Install", "spy.XHARPyQE.install() >> html.Update()",
                        width=30, hint="Download the latest XHARPy-QE release"))
