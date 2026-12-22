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
from .settings import (ACCURACY_CHOICES, FAMILY_CHOICES, PARTITION_CHOICES, QUALITY_CHOICES,
                       SPIN_CHOICES)

LABEL = 22   # % of the row for a label
FIELD = 28   # % of the row for its field

HELP = {
  "Atomic-Datasets": (
    "# Atomic datasets (left)\n"
    "Atomic datasets describe each element's core region in the plane-wave "
    "calculation: Ultrasoft and Norm-conserving pseudopotentials, or PAW "
    "datasets, which reconstruct the all-electron wavefunction. Ultrasoft "
    "(PSLibrary) and Norm-conserving (ONCV, SPMS recipes) use a matched "
    "all-electron reconstruction for the form factors.\n\n"
    "The datasets are generated with PBE on first use and cached in the Olex2 "
    "data folder.\n\n"
    "# Functional (right)\n"
    "The functional list depends on the datasets: R2SCAN is a meta-GGA and "
    "requires norm-conserving pseudopotentials. Functionals are sorted by their "
    "performance in the XHARPy-QE functional benchmark, best first. The SCF uses "
    "the selected functional on top of the PBE datasets."),
  "Explicit-Electrons": (
    "# Explicit electrons (right)\n"
    "Ultrasoft and PAW datasets only. The innermost electrons of each atom are held fixed, as in the free atom; "
    "only the outer electrons are calculated in the crystal. This setting decides "
    "how many of the inner electrons are calculated as well.\n\n"
    "Standard: a well-tested choice for every element. Keep it unless one of the "
    "cases below applies.\n\n"
    "More (slower): also calculates the next inner shell. Use it with "
    "high-resolution data of heavier atoms, and for the elements where Standard "
    "holds that shell fixed:\n"
    "- Fe, Ni, Cu, Zn, Pd, Ag, Cd, Ir, Pt, Hg\n"
    "- Hf to Au\n"
    "- Ce to Lu (also needed for a moment on the 4f electrons)\n"
    "- Ge, As, Se, Br, Sb, Te, I\n"
    "For all other elements, More calculates the same electrons as Standard. "
    "More raises the cutoffs and the run time: Fe has 16 instead of 8 calculated "
    "electrons and needs 71 instead of 46 Ry.\n\n"
    "Fewer (faster): for quick tests only. Elements without such a dataset use "
    "Standard.\n\n"
    "Each choice is prepared once and kept; changing it starts the next cycle "
    "from scratch. The datasets used (PSLibrary recipes) are listed in the "
    "console, the table header and the CIF. Norm-conserving datasets offer one "
    "choice per element, so the setting is hidden for them."),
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
    "# k-points (left)\n"
    "'gamma' runs at the Gamma point only, which suits most molecular "
    "crystals. Give three integers, such as 2 2 1, for a Monkhorst-Pack grid in "
    "small cells.\n\n"
    "# Threads (right)\n"
    "OpenMP threads used by xharpy-qe.x; auto uses every core but one, which "
    "stays free for Olex2.\n\n"
    "# Restarts between cycles\n"
    "Each HAR cycle starts from the density, wavefunctions and partition of the "
    "previous cycle when the model only moved a little: same settings, same atoms "
    "and element types, same cell, and no atom moved by more than 0.3 A. "
    "Otherwise it starts from scratch, and the console says why. A restarted run "
    "that fails is repeated from scratch automatically.\n\n"
    "# Work folder\n"
    "The calculation writes large temporary files to olex2/XHARPyQE next to the "
    "structure. Keep the structure in a local folder, not in Dropbox, OneDrive or "
    "another synchronised folder."),
  "Spin": (
    "Closed shell: a spin-restricted calculation; a cell with an odd number of "
    "electrons cannot be computed.\n\n"
    "Unpaired electrons: a collinear spin-polarised SCF with the moment fixed to the "
    "unpaired electrons per asymmetric unit times the asymmetric units in the cell, "
    "i.e. the same moment everywhere (ferromagnetic alignment). Use 1 for a radical, "
    "2 for a triplet and 0.5 for a radical on a twofold special position. The cell "
    "total must be a whole number with the parity of the cell's electron count.\n\n"
    "The line below shows the resulting count per unit cell, or in red why the "
    "input is refused.\n\n"
    "Site moments: unpaired electrons per atom, for broken-symmetry and "
    "antiferromagnetic states; the cell moment follows from them. See the help of "
    "the table.\n\n"
    "The total density of both spin channels is partitioned.\n\n"
    "# Charge and Multiplicity (NoSpherA2 Properties)\n"
    "XHARPy-QE uses the Charge field of the NoSpherA2 Properties: the unit cell must "
    "be neutral, so it must be 0. Multiplicity (2S + 1) describes one molecule: "
    "leave it at 1, or make it agree with Spin. Unpaired electrons takes "
    "Multiplicity - 1 as its starting value; Closed shell needs Multiplicity 1. "
    "A disagreement is shown in red below Spin and stops the calculation. Site "
    "moments ignore Multiplicity: the spin follows from the unpaired electrons per "
    "atom."),
  "Site-Moments": (
    "Unpaired electrons per atom (Bohr magnetons) on the atoms of the asymmetric "
    "unit, signed "
    "(e.g. Cu1 1, Cu2 -1). Blank = none. Only a starting guess. The info box of a "
    "row lists common values for its elements. After editing the model, Update list "
    "reads the atoms and symmetry again; moments of deleted or renamed atoms are "
    "removed.\n\n"
    "Reversing elements: tick a symmetry element to put the opposite moment on its "
    "images. It applies to all atoms alike; the only per-atom choice is the sign. "
    "Greyed: no consistent order, or it maps an atom with a moment onto itself.\n\n"
    "Antiferromagnetically coupled centres get opposite signs, within the asymmetric "
    "unit or by a reversing element. A cell moment of 0 does not mean a "
    "non-magnetic structure.\n\n"
    "Cell moment: the sum of the moments over the unit cell (an atom on a special "
    "position once, reversed images negative), rounded to a whole count that fits "
    "the electrons; 0 for an antiferromagnetic order. Only magnetic cells equal to "
    "the unit cell; runs are slower (less symmetry)."),
  "Partition": (
    "# Partition (left)\n"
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
    "# Accuracy (right)\n"
    "Sets the convergence of the MBIS/EMBIS fit and the angular grid of "
    "the one-centre corrections: Test for quick checks, Work for the refinement "
    "cycles, Publish for the final cycles. NoSpherA2's Test, Work and Final "
    "buttons set it to Test, Work and Publish."),
  "Iterative-HAR": (
    "# Iterative (left)\n"
    "Repeats table calculation and refinement until the model converges. Both "
    "Iterative and Max Cycles are NoSpherA2 settings shared with the other table "
    "sources.\n\n"
    "# Update .tscb / Max Cycles (right)\n"
    "Without Iterative, Update .tscb computes one table for the current model. "
    "With Iterative, Max Cycles limits the number of cycles."),
  "Diagnostics": (
    "# Diagnostics output (left)\n"
    "Writes detailed diagnostics, XH_* markers and internal "
    "timings to the XHARPy-QE log in the olex2/XHARPyQE folder next to the "
    "structure. Without it the log keeps a short summary per stage.\n\n"
    "# Status (right)\n"
    "Prints the installed XHARPy-QE version, the data folders and the "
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


def _text(key: str, label: str, disabled: bool = False, refresh: bool = False) -> str:
  box = ui.textbox("XHQE_" + key, _get(key), _set(key) + (" >> html.Update()" if refresh else ""))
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


def _check_cell(key: str, label: str, refresh: bool = False, width: int = FIELD) -> str:
  """A checkbox and its label inside one cell of exactly `width` %, so that the
  checkbox (wider than the 1% cell labeled_checkbox gives it) cannot push the
  cells to its right out of line with the rows above and below."""
  update = " >> html.Update()" if refresh else ""
  box = ui.checkbox("XHQE_" + key, label, _get(key),
                    "spy.SetParam('snum.xharpyqe.%s', True)%s" % (key, update),
                    "spy.SetParam('snum.xharpyqe.%s', False)%s" % (key, update))
  return """
  <td width="%d%%" align="left">
    <table border="0" width="100%%" cellpadding="0" cellspacing="0"><tr>
      <td width="1%%" align="left">%s</td>
      <td align="left"><b>%s </b></td>
    </tr></table>
  </td>""" % (width, box, label)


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


def _heading(help_key: str, text: str) -> str:
  """A sub-heading row inside the settings block."""
  return _row(help_key, '\n  <td width="100%%" align="left"><i>%s</i></td>' % text)


def _attr(text: str) -> str:
  """Text safe inside a double-quoted HTML attribute."""
  import html
  return html.escape(text, quote=True)


def _note(help_key: str, text: str, error: bool = False) -> str:
  import html
  text = html.escape(text)
  if error:
    text = '<font color="#c00000">%s</font>' % text
  return _row(help_key, '\n  <td width="100%%" align="left">%s</td>' % text)


def _moment_help(cell, row) -> str:
  """Help key for one row of the moment grid: its info button shows the common
  moments of the elements on that row before the general help of the table."""
  from . import spin
  elements = []
  for _, rep in row:
    element = cell.atoms[rep].element
    if element not in elements and spin.moment_hint(element):
      elements.append(element)
  if not elements:
    return "Site-Moments"
  key = "Common-Moments-" + "-".join(elements)
  from .pseudo import quality_note
  blocks = ["<b>%s</b><br>%s%s" % (e, "<br>".join(_attr(part) for part in
                                                 spin.moment_hint(e).split("; ")),
                                  "<br><i>%s</i>" % _attr(quality_note(e)) if quality_note(e) else "")
            for e in elements]
  OV.SetVar(_help_var(key), "<br><br>".join(blocks)
            + "<br><br><i>Unpaired electrons per atom (2S, Bohr magnetons), as a starting "
               "guess. Unreliable for metal-metal bonds and low oxidation states.</i>")
  return key


def _help_html(text: str) -> str:
  """Help boxes render HTML: keep the paragraphs and line breaks of the help text;
  a line starting with "# " is a bold heading (one per control of a two-part row)."""
  import html
  lines = [("<b>%s</b>" % html.escape(l[2:], quote=False)) if l.startswith("# ")
           else html.escape(l, quote=False) for l in text.split("\n")]
  return "<br>".join(lines)


def _spin_check(cell, sites: bool) -> str:
  """What the spin input gives for the unit cell, or why it is refused: the per
  asymmetric unit count is easy to get wrong for atoms on special positions."""
  from . import spin
  try:
    if sites:
      setup = spin.setup(cell, 0.0, OV.GetParam("snum.xharpyqe.site_moments", ""),
                         OV.GetParam("snum.xharpyqe.spin_flip_ops", ""))
    else:
      setup = spin.setup(cell, float(OV.GetParam("snum.xharpyqe.unpaired_electrons", 0) or 0))
  except (spin.SpinError, ValueError) as e:
    return _note("Spin", str(e), error=True)
  if sites and not setup.site_moments:
    return _note("Site-Moments", "No unpaired electrons set yet: closed shell.")
  return _note("Spin", "Gives %d unpaired electron(s) per unit cell (%d asymmetric units)."
               % (setup.tot_magnetization, cell.asu_count))


def _tidy_spin_params(cell) -> str:
  """Remove starting moments of atoms that were deleted or renamed, and reversing
  elements the structure no longer has; a note says what was removed."""
  from . import spin
  notes = []
  stored = str(OV.GetParam("snum.xharpyqe.site_moments", "") or "")
  text, dropped, broken = spin.tidy_site_moments(stored, cell.labels)
  if text != stored.strip():
    OV.SetParam("snum.xharpyqe.site_moments", text)
  if dropped:
    notes.append("Removed the unpaired electrons of %s: no longer in the model "
                 "(deleted or renamed)." % ", ".join(dropped))
  if broken:
    notes.append("Ignored %s in the stored moments: no number given."
                 % ", ".join("'%s'" % b for b in broken))
  stored = str(OV.GetParam("snum.xharpyqe.spin_flip_ops", "") or "")
  text, dropped = spin.tidy_generators(stored, cell)
  if text != stored.strip():
    OV.SetParam("snum.xharpyqe.spin_flip_ops", text)
  if dropped:
    notes.append("Unticked %s: not a symmetry element of this structure any more."
                 % "; ".join(dropped))
  return "".join(_note("Site-Moments", n) for n in notes)


def _spin_rows() -> str:
  """Spin mode; the unpaired electrons per asymmetric unit; or, for site moments, a
  table of starting moments and of the independent symmetry elements that may
  reverse them, greyed out where no consistent order allows it."""
  from . import spin
  from .service import _requested_multiplicity
  mode = str(OV.GetParam("snum.xharpyqe.spin_mode", "closed")).strip().lower()
  multiplicity = _requested_multiplicity()
  try:
    unpaired = float(OV.GetParam("snum.xharpyqe.unpaired_electrons", 0) or 0)
  except ValueError:
    unpaired = 0.0
  if mode == "unpaired" and unpaired == 0 and multiplicity > 1:
    unpaired = float(multiplicity - 1)    # NoSpherA2's Multiplicity as the default
    OV.SetParam("snum.xharpyqe.unpaired_electrons", unpaired)
  first = _combo("spin_mode", "Spin", SPIN_CHOICES, _set("spin_mode") + " >> html.Update()")
  if mode == "unpaired":
    first += _text("unpaired_electrons", "Unpaired e/ASU", refresh=True)
  elif mode == "sites":
    first += ui.button("XHQE_Update_Sites", "Update list", "html.Update()", width=LABEL + FIELD,
                       hint="Read the atoms and symmetry of the current model again")
  head = _row("Spin", first)
  conflict = spin.multiplicity_conflict(mode, unpaired, multiplicity)
  if conflict:
    head += _note("Spin", conflict, error=True)
  if mode not in ("unpaired", "sites"):
    return head

  from . import olex_model
  try:
    cell = olex_model.current_cell()
    if mode == "unpaired":
      return head + _spin_check(cell, sites=False)
    # the model may have changed since the moments were set: drop what no longer fits
    head += _tidy_spin_params(cell)
    moments = spin.parse_site_moments(OV.GetParam("snum.xharpyqe.site_moments", ""), cell.labels)
    elements = spin.elements(cell, moments)
  except Exception as e:
    return head + _note("Site-Moments", str(e), error=True)
  rows = ""

  # starting moments: a fixed grid of two atoms per row, padded so an odd last
  # atom keeps its width; hydrogen only once it carries a moment
  rows += _heading("Site-Moments", "Unpaired electrons per atom")
  shown = [(l, a) for l, a in zip(cell.labels, cell.representatives)
           if cell.atoms[a].element != "H" or moments.get(l)]
  cells = []
  for label, rep in shown:
    value = "%g" % moments[label] if moments.get(label) else ""
    box = ui.textbox("XHQE_moment_%s" % label, value,
                     "spy.XHARPyQE.set_moment('%s', html.GetValue('~name~')) >> html.Update()"
                     % label)
    hint = spin.moment_hint(cell.atoms[rep].element)
    if hint:
      hint = "%s: %s" % (cell.atoms[rep].element, hint)
      box = box.replace('onleave=""', 'onleave="" hint="%s"' % _attr(hint), 1)
    cells.append('\n  <td width="%d%%" align="right">%s&nbsp;&nbsp;</td>'
                 '\n  <td width="%d%%" align="left">%s</td>' % (LABEL, label, FIELD, box))
  filler = '\n  <td width="%d%%"></td>\n  <td width="%d%%"></td>' % (LABEL, FIELD)
  for i in range(0, len(cells), 2):
    pair = cells[i:i + 2]
    rows += _row(_moment_help(cell, shown[i:i + 2]),
                 *(pair + [filler] * (2 - len(pair))))

  # independent symmetry elements; a stored choice that became unavailable is dropped
  stored = str(OV.GetParam("snum.xharpyqe.spin_flip_ops", "") or "").strip()
  chosen = set(spin.parse_generators(stored, cell)) if stored else set()
  dropped = [e for e in elements if e.index in chosen and not e.available]
  if dropped:
    chosen -= {e.index for e in dropped}
    OV.SetParam("snum.xharpyqe.spin_flip_ops",
                "; ".join(cell.operation_labels[k] for k in sorted(chosen)))
  if not elements:
    return (head + _spin_check(cell, sites=True) + rows
            + _heading("Site-Moments", "No symmetry element can reverse the spins (P1)"))
  rows += _heading("Site-Moments", "Symmetry elements that reverse the spins")
  for number, e in enumerate(elements, start=1):
    text = "%s&nbsp;&nbsp;&nbsp;%s" % (e.name, e.label.replace(",", ", "))
    if not e.available:
      text += "&nbsp;&nbsp;&nbsp;(%s%s)" % (e.reason, "; unticked" if e in dropped else "")
    check = ui.labeled_checkbox(
      "XHQE_reverse_%d" % number, text,
      "true" if e.index in chosen else "false",
      "spy.XHARPyQE.set_reversing(%d, True) >> html.Update()" % number,
      "spy.XHARPyQE.set_reversing(%d, False) >> html.Update()" % number,
      width=2 * (LABEL + FIELD) - 1)
    if not e.available:
      check = check.replace('disabled="false"', 'disabled="true"')
    rows += _row("Site-Moments", check)
  return head + _spin_check(cell, sites=True) + rows


def _quality_hint() -> str:
  """Which elements of the current model Explicit electrons: More changes ('' without a model)."""
  from . import olex_model
  from .pseudo import HIGH_ADDS
  try:
    elements = list(dict.fromkeys(a.element for a in olex_model.current_cell().atoms))
  except Exception:
    return ""
  changed = ["%s (%s)" % (e, HIGH_ADDS[e]) for e in elements if e in HIGH_ADDS]
  if not changed:
    return "In this structure, More calculates the same electrons as Standard."
  return ("In this structure, More also calculates the inner shells of %s; the other "
          "elements are calculated as with Standard." % ", ".join(changed))


def _cutoff_row(family: str) -> str:
  """'Use recommended' and, for PSLibrary datasets, Explicit electrons next to it;
  the info button then also explains that choice for the current structure."""
  if family == "nc":
    return _row("Cutoffs", _caption("Cutoffs/Basis"),
                _check("recommended_cutoffs", "Use recommended", refresh=True,
                       width=2 * (LABEL + FIELD) - LABEL))
  key = "Cutoffs-Basis"
  hint = _quality_hint()
  OV.SetVar(_help_var(key), _help_html("# Cutoffs/Basis (left)\n" + HELP["Cutoffs"] + "\n\n"
                                       + HELP["Explicit-Electrons"]
                                       + ("\n\n" + hint if hint else "")))
  return _row(key, _caption("Cutoffs/Basis"),
              _check_cell("recommended_cutoffs", "Use recommended", refresh=True),
              _combo("dataset_quality", "Explicit electrons", QUALITY_CHOICES))


def settings_block() -> str:
  for key, text in HELP.items():
    OV.SetVar(_help_var(key), _help_html(text))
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
    + _cutoff_row(family)
    + _row("Cutoffs",
           _text("ecutwfc", "Wavefunction (Ry)", disabled=recommended),
           _text("ecutrho", "Density (Ry)", disabled=recommended))
    + _row("SCF-Options", _text("kpoints", "k-points"), _text("threads", "Threads"))
    + _spin_rows()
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
