"""Tests for the layers that do not need Olex2 or cctbx.

  python -m unittest discover -s tests
"""
import datetime
import os
import re
import shutil
import sys
import tempfile
import unittest
import zipfile
from unittest import mock

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "plugin-XHARPyQE"))

from xhqe import (binaries, calculation, functionals, process, pseudo, qe_input,  # noqa: E402
                  refine_details, settings)
from xhqe.crystal import CellAtom, P1Cell  # noqa: E402
from xhqe import spin  # noqa: E402
from xhqe.settings import CalculationSettings, SettingsError, from_params, parse_kpoints  # noqa: E402

CUBE = ((10.0, 0.0, 0.0), (0.0, 10.0, 0.0), (0.0, 0.0, 10.0))


def water_pair() -> P1Cell:
  """Two water molecules related by an inversion centre; the asymmetric unit is one molecule."""
  sites = [("O", (0.1, 0.1, 0.1)), ("H", (0.18, 0.1, 0.1)), ("H", (0.1, 0.18, 0.1))]
  atoms = []
  for index, (element, x) in enumerate(sites):
    atoms.append(CellAtom(element, x, index))
    atoms.append(CellAtom(element, tuple(1.0 - v for v in x), index))
  return P1Cell(CUBE, tuple(atoms), ("O1", "H1", "H2"), (0, 2, 4), electrons=20,
                masses=(("O", 15.999), ("H", 1.008)))


class NeutralCellTest(unittest.TestCase):
  def with_charges(self, charges):
    import dataclasses
    return dataclasses.replace(water_pair(), charges=charges)

  def test_neutral_and_balanced_ions_pass(self):
    calculation.require_neutral(water_pair())
    # O2- and two H+ per molecule: ionic types that balance are fine
    cell = self.with_charges((-2, 1, 1))
    self.assertEqual(cell.net_charge, 0)
    calculation.require_neutral(cell)

  def test_net_charge_is_refused(self):
    cell = self.with_charges((0, 1, 0))         # H1+ on both images: +2 per cell
    self.assertEqual(cell.net_charge, 2)
    with self.assertRaisesRegex(calculation.CalculationError, r"net charge of \+2.*H1 \+1"):
      calculation.require_neutral(cell)

  def test_requested_charge_is_refused(self):
    with self.assertRaisesRegex(calculation.CalculationError, "Charge is -1"):
      calculation.require_neutral(water_pair(), -1)


class SettingsTest(unittest.TestCase):
  def test_defaults_from_empty_getter(self):
    s = from_params(lambda key, default: default)
    self.assertEqual(s, CalculationSettings())

  def test_strings_from_phil_are_parsed(self):
    values = {"partition": "MBIS", "kpoints": "2,2,1", "threads": "8", "diagnostics": "True"}
    s = from_params(lambda key, default: values.get(key, default))
    self.assertEqual((s.partition, s.kpoints, s.threads, s.diagnostics), ("mbis", (2, 2, 1), 8, True))

  def test_kpoints(self):
    self.assertIsNone(parse_kpoints("Gamma"))
    self.assertEqual(parse_kpoints("3"), (3, 3, 3))
    with self.assertRaises(SettingsError):
      parse_kpoints("2 2")

  def test_invalid_values_are_reported_together(self):
    with self.assertRaises(SettingsError) as ctx:
      CalculationSettings(partition="iam", ecutwfc=40.0, ecutrho=100.0).validated()
    self.assertIn("partition", str(ctx.exception))
    self.assertIn("density cutoff", str(ctx.exception))

class InputTest(unittest.TestCase):
  def test_pw_input(self):
    s = CalculationSettings(kpoints=(2, 2, 2), functional="rpbe")
    text = qe_input.pw_input(water_pair(), {"O": "O.UPF", "H": "H.UPF"}, s, restart=True)
    self.assertIn("nat = 6", text)
    self.assertIn("ntyp = 2", text)
    self.assertNotIn("nspin", text)
    self.assertNotIn("tot_charge", text)
    self.assertIn("startingpot = 'file'", text)
    self.assertIn("pseudo_dir = './pseudo'", text)
    self.assertIn("  2 2 2 0 0 0", text)
    self.assertIn("input_dft = 'XC-000I-000I-117L-130L'", text)
    species = text.split("ATOMIC_SPECIES\n")[1].splitlines()[:2]
    self.assertEqual([l.split()[0] for l in species], ["O", "H"])
    self.assertIn("15.99900", species[0])
    positions = text.split("ATOMIC_POSITIONS crystal\n")[1].splitlines()[:6]
    self.assertEqual(len(positions), 6)

  def test_missing_pseudopotential(self):
    with self.assertRaises(ValueError):
      qe_input.pw_input(water_pair(), {"O": "O.UPF"}, CalculationSettings(), False)

  def test_xharpy_input_maps_labels_to_representatives(self):
    text = qe_input.xharpy_input(water_pair(), CalculationSettings(partition="embis_fixed_core"),
                                 "x.hkl", "w.tscb", "p.state", {"O": "O.xae", "H": "H.xae"})
    self.assertIn("scatterer_labels = 'O1 H1 H2'", text)
    self.assertIn("scatterer_atom_indices = '1 3 5'", text)
    self.assertIn("output_format = 'tscb'", text)
    self.assertIn("partition_state_file = 'p.state'", text)
    hirshfeld = qe_input.xharpy_input(water_pair(), CalculationSettings(partition="hirshfeld"),
                                      "x.hkl", "w.tscb", "p.state", {"O": "O.xae", "H": "H.xae"})
    self.assertNotIn("partition_state", hirshfeld)

  def test_threads_default_to_auto(self):
    self.assertEqual(CalculationSettings().threads, 0)
    for text, value in (("auto", 0), ("", 0), ("6", 6), (" 2 ", 2)):
      self.assertEqual(settings.parse_threads(text), value)
    with self.assertRaises(SettingsError):
      settings.parse_threads("many")

  def test_default_partition_is_hirshfeld(self):
    self.assertEqual(CalculationSettings().partition, "hirshfeld")
    self.assertEqual(settings.PARTITIONS[0], "hirshfeld")

  def test_conv_thr_scales_with_the_atoms(self):
    self.assertEqual(CalculationSettings().conv_thr_per_atom, 1e-7)
    text = qe_input.pw_input(water_pair(), {"O": "O.UPF", "H": "H.UPF"},
                             CalculationSettings(conv_thr_per_atom=1e-8), False)
    self.assertIn("conv_thr = 6.0000000000d-08", text)

  def test_minimum_ecutrho(self):
    # 10 A axis, |h| = 12 -> d = 0.83 A; G = 2 pi h / a in bohr^-1, ecutrho = G^2 Ry
    need = qe_input.minimum_ecutrho(water_pair(), [(12, 0, 0), (-3, 4, 1)])
    a_bohr = 10.0 / 0.529177210903
    self.assertAlmostEqual(need, (2 * 3.141592653589793 * 12 / a_bohr) ** 2, places=6)

  def test_hkl_text(self):
    self.assertEqual(qe_input.hkl_text([(1, 0, 0), (-1, 2, 3)]), "   1    0    0\n  -1    2    3\n")


UPF_HEADER = '<PP_HEADER element="%s" wfc_cutoff="%s" rho_cutoff="%s" functional="PBE"/>'
SUGGESTED = {"O": (46.6, 323.0), "H": (35.2, 180.4)}


class FakePseudos:
  def __init__(self, folder):
    self.folder = folder

  def path(self, e, functional, family, quality="recommended"):
    return os.path.join(self.folder, "%s.%s.%s.UPF" % (e, functional, family))

  def companion(self, e, functional, family, quality="recommended"):
    return self.path(e, functional, family)[:-4] + ".xae"

  def recipe(self, e, functional, family, quality="recommended"):
    return ""

  def ensure(self, elements, functional, family, on_output=None, should_stop=None,
             quality="recommended"):
    paths = {}
    for e in elements:
      paths[e] = self.path(e, functional, family)
      with open(paths[e], "w") as f:
        f.write(UPF_HEADER % ((e,) + SUGGESTED[e]))
      with open(self.companion(e, functional, family), "w") as f:
        f.write("xae")
    return paths


class LicenseTest(unittest.TestCase):
  def test_installed_plugin_carries_the_licence(self):
    # install.py copies only plugin-XHARPyQE, so the BSD notice must be inside it too
    root = os.path.join(os.path.dirname(__file__), "..")
    with open(os.path.join(root, "LICENSE")) as a, \
         open(os.path.join(root, "plugin-XHARPyQE", "LICENSE")) as b:
      text = a.read()
      self.assertEqual(text, b.read())
    self.assertIn("BSD 3-Clause License", text)


class MultiplicityTest(unittest.TestCase):
  def test_parse(self):
    self.assertEqual(spin.parse_multiplicity("3"), 3)
    self.assertEqual(spin.parse_multiplicity(""), 1)
    self.assertEqual(spin.parse_multiplicity("x"), 1)
    self.assertEqual(spin.parse_multiplicity(0), 1)

  def test_conflicts(self):
    c = spin.multiplicity_conflict
    for mode in ("closed", "unpaired", "sites"):      # the default says nothing
      self.assertEqual(c(mode, 2.0, 1), "")
    self.assertIn("Closed shell", c("closed", 0.0, 3))
    self.assertIn("(2 per asymmetric unit)", c("closed", 0.0, 3))
    self.assertEqual(c("unpaired", 2.0, 3), "")
    self.assertIn("Unpaired e/ASU is 1", c("unpaired", 1.0, 3))
    self.assertEqual(c("sites", 0.0, 2), "")              # site moments ignore it


class ThreadsTest(unittest.TestCase):
  def test_auto_leaves_one_core(self):
    with mock.patch.object(os, "cpu_count", return_value=12):
      self.assertEqual(CalculationSettings().thread_count, 11)
      self.assertEqual(CalculationSettings(threads=4).thread_count, 4)
    with mock.patch.object(os, "cpu_count", return_value=1):
      self.assertEqual(CalculationSettings().thread_count, 1)


class DatasetQualityTest(unittest.TestCase):
  LIST = ("element family quality recipe source\n"
          "Fe paw high Fe-spn-kjpaw_psl.1.0.0 paw_ps_high.job\n"
          "Fe paw low Fe-n-kjpaw_psl.1.0.0 paw_ps_low.job\n"
          "Hf paw high Hf-spdfn-kjpaw_psl.1.0.0 paw_ps_high.job\n"
          "Hf paw high Hf-spfn-kjpaw_psl.1.0.0 paw_ps_high.job\n"
          "Au paw low Au-n-kjpaw_psl.1.0.0 paw_ps_low.job\n"
          "Au paw low Au-spn-kjpaw_psl.1.0.1 paw_ps_low.job\n"
          "W paw low W-spn-kjpaw_psl.1.0.0 paw_ps_low.job\n"
          "W paw low W-spn-kjpaw_psl.1.0.1 paw_ps_low.job\n"
          "H uspp high H-rrkjus_psl.1.0.0 us_ps_high.job\n")

  def test_catalogue_and_choice(self):
    cat = pseudo.parse_catalogue(self.LIST)
    self.assertEqual(cat[("Fe", "paw", "high")], ["Fe-spn-kjpaw_psl.1.0.0"])
    self.assertEqual(pseudo.choose_recipe(cat[("Hf", "paw", "high")], "high"),
                     "Hf-spdfn-kjpaw_psl.1.0.0")              # most semicore
    self.assertEqual(pseudo.choose_recipe(cat[("Au", "paw", "low")], "low"),
                     "Au-n-kjpaw_psl.1.0.0")                  # fewest semicore
    self.assertEqual(pseudo.choose_recipe(cat[("W", "paw", "low")], "low"),
                     "W-spn-kjpaw_psl.1.0.1")                 # then the newest
    self.assertEqual(pseudo.semicore_shells("H-rrkjus_psl.1.0.0"), 0)
    self.assertNotIn(("Ca", "paw", "low"), cat)

  def test_quality_notes(self):
    self.assertIn("also calculates the 3s3p shell", pseudo.quality_note("Fe"))
    self.assertIn("5s5p and 4f shells", pseudo.quality_note("Pt"))
    self.assertIn("4f", pseudo.quality_note("Gd"))
    for same in ("Ga", "In", "Co", "Mn", "La", "O", "H"):   # same shells in both tiers
      self.assertEqual(pseudo.quality_note(same), "")

  def test_nc_has_one_tier(self):
    self.assertEqual(pseudo.effective_quality("nc", "high"), "recommended")
    self.assertEqual(pseudo.effective_quality("paw", "high"), "high")
    lib = pseudo.PseudoLibrary("/x", {})
    self.assertTrue(lib.path("Fe", "pbe", "nc", "high").endswith("Fe.pbe.nc.recommended.UPF"))
    self.assertTrue(lib.path("Fe", "pbe", "paw", "high").endswith("Fe.pbe.paw.high.UPF"))
    self.assertEqual(lib.tier_recipe("Fe", "nc", "high"), "")

  def test_recipe_from_log(self):
    self.assertEqual(pseudo._recipe_from_log(
      "x\nRecipe source: paw_ps_high.job : Fe-spn-kjpaw_psl.1.0.0\nRecipe source URL: u\n"),
      "Fe-spn-kjpaw_psl.1.0.0")
    self.assertEqual(pseudo._recipe_from_log("Recipe: 26_Fe_16_1.6_2.2_pbe_n_v1.0\n"),
                     "26_Fe_16_1.6_2.2_pbe_n_v1.0")

  def test_generation_uses_the_tier_recipe(self):
    tmp = tempfile.mkdtemp()
    self.addCleanup(shutil.rmtree, tmp)
    lib = pseudo.PseudoLibrary(tmp, {"paw": "ps.exe"})
    lib._catalogue = pseudo.parse_catalogue(self.LIST)
    inputs, notes = [], []

    def fake_run(cmd, cwd, log_path, env=None, on_output=None, should_stop=None):
      with open(os.path.join(cwd, "pseudo.in")) as f:
        text = f.read()
      inputs.append(text)
      prefix = re.search(r"prefix = '([^']+)'", text).group(1)
      recipe = re.search(r"recipe = '([^']+)'", text)
      with open(log_path, "w") as f:
        f.write("Recipe source: job : %s\n" % (recipe.group(1) if recipe else "Ca-spn-kjpaw_psl.1.0.0"))
      for ext in (".UPF", ".xae"):
        open(os.path.join(cwd, prefix + ext), "w").close()

    with mock.patch.object(pseudo.process, "run", fake_run):
      lib.ensure(["Hf", "Ca"], "pbe", "paw", notes.append, quality="high")
    self.assertIn("quality = 'high'\n  recipe = 'Hf-spdfn-kjpaw_psl.1.0.0'", inputs[0])
    self.assertIn("quality = 'recommended'", inputs[1])
    self.assertNotIn("recipe =", inputs[1])
    self.assertTrue(any("Explicit electrons 'More' has no dataset for Ca" in n for n in notes))
    self.assertEqual(lib.recipe("Hf", "pbe", "paw", "high"), "Hf-spdfn-kjpaw_psl.1.0.0")
    self.assertEqual(lib.recipe("Ca", "pbe", "paw", "high"), "Ca-spn-kjpaw_psl.1.0.0")

  def test_settings_and_record(self):
    s = settings.from_params(lambda k, d: {"family": "paw", "functional": "pbe", "dataset_quality": "High"}.get(k, d))
    self.assertEqual(s.dataset_quality, "high")
    self.assertIn("Atomic datasets: PAW, explicit electrons: More (slower)", settings.describe(s))
    with self.assertRaises(settings.SettingsError):
      settings.from_params(lambda k, d: {"dataset_quality": "best"}.get(k, d))
    data = refine_details.fields(s, "0.2.1", datetime.datetime(2026, 12, 22), 0, "closed shell",
                                 "Fe Fe-spn-kjpaw_psl.1.0.0; O O-n-kjpaw_psl.1.0.0")
    self.assertEqual(data["dataset_quality"], "high")
    self.assertIn("NSA2_XHARPY.recipes: Fe Fe-spn-kjpaw_psl.1.0.0; O O-n-kjpaw_psl.1.0.0",
                  refine_details.header_lines(data))
    data.update(partition="hirshfeld", accuracy_mode="work")
    cif = refine_details.text(data)
    self.assertIn("QUALITY:          PSLibrary high quality", cif)
    self.assertIn("RECIPES:          Fe Fe-spn-kjpaw_psl.1.0.0;", cif)
    self.assertTrue(all(len(l) <= 80 for l in cif.split("Please cite")[0].splitlines()))
    self.assertIn("for PBE (high-quality recipes Fe-spn-kjpaw_psl.1.0.0, O-n-kjpaw_psl.1.0.0)",
                  " ".join(refine_details.report(data, "x").split()))
    nc = refine_details.fields(CalculationSettings(dataset_quality="high"), "0.2.1",
                               datetime.datetime(2026, 12, 22))
    self.assertEqual(nc["dataset_quality"], "recommended")


class CalculationTest(unittest.TestCase):
  def setUp(self):
    self.tmp = tempfile.mkdtemp()
    self.work = os.path.join(self.tmp, "work")
    self.toolchain = binaries.Toolchain(self.tmp, "qe.exe", "ps.exe", "oncv.exe")
    self.calls = []

  def tearDown(self):
    shutil.rmtree(self.tmp)

  def fake_run(self, cmd, cwd, log_path, env=None, on_output=None, should_stop=None):
    with open(os.path.join(cwd, "pw.in")) as f:
      self.calls.append((cmd, cwd, env, f.read()))
    with open(os.path.join(cwd, "xharpy.in")) as f:
      self.xharpy_in = f.read()
    os.makedirs(os.path.join(cwd, "qe_tmp", "xhqe.save"), exist_ok=True)
    open(os.path.join(cwd, "qe_tmp", "xhqe.save", "data-file-schema.xml"), "w").close()
    open(os.path.join(cwd, "water.tscb"), "wb").close()
    open(log_path, "w").close()

  def compute(self, cell=None, **settings):
    return calculation.compute(cell or water_pair(), [(1, 0, 0), (-1, 0, 0)],
                               CalculationSettings(**settings), self.toolchain,
                               FakePseudos(self.tmp), self.work, "water")

  def test_files_and_restart(self):
    with mock.patch.object(process, "run", self.fake_run):
      result = self.compute(threads=3)
      self.compute(threads=3)
    self.assertTrue(result.table.endswith("water.tscb"))
    for name in ("pw.in", "xharpy.in", "xharpy.hkl", "pseudo/O.pbe.nc.UPF",
                 "pseudo/O.pbe.nc.xae"):
      self.assertTrue(os.path.isfile(os.path.join(self.work, name)), name)
    first, second = self.calls
    self.assertEqual(first[0], ["qe.exe", "-in", "pw.in"])
    self.assertEqual(first[2], {"OMP_NUM_THREADS": "3"})
    self.assertNotIn("startingpot", first[3])
    self.assertIn("startingpot = 'file'", second[3])

  def moved(self, shift_frac, element=None):
    """water_pair with the first atom shifted along a (10 A axis) and optionally retyped."""
    cell = water_pair()
    first = cell.atoms[0]
    atoms = (CellAtom(element or first.element, (first.frac[0] + shift_frac,) + first.frac[1:],
                      first.asym_index),) + cell.atoms[1:]
    return P1Cell(cell.cell_vectors, atoms, cell.labels, cell.representatives,
                  cell.electrons, cell.masses)

  def test_small_moves_restart_large_moves_do_not(self):
    with mock.patch.object(process, "run", self.fake_run):
      self.compute()
      self.compute(cell=self.moved(0.01))     # 0.1 A, a typical HAR shift
      self.compute(cell=self.moved(0.10))     # 1.0 A from the last cycle
    self.assertIn("startingpot = 'file'", self.calls[1][3])
    self.assertNotIn("startingpot", self.calls[2][3])

  def test_retyped_atom_starts_cold(self):
    with mock.patch.object(process, "run", self.fake_run):
      self.compute()
      self.compute(cell=self.moved(0.0, element="H"))
    self.assertNotIn("startingpot", self.calls[1][3])

  def test_failed_restart_is_repeated_from_scratch(self):
    attempts = []

    def fail_restarts(cmd, cwd, log_path, env=None, on_output=None, should_stop=None):
      self.fake_run(cmd, cwd, log_path, env, on_output, should_stop)
      attempts.append("startingpot" in self.calls[-1][3])
      if attempts[-1]:
        raise process.ProcessFailed(cmd, 1, log_path)

    with mock.patch.object(process, "run", fail_restarts):
      self.compute()
      result = self.compute()
    self.assertEqual(attempts, [False, True, False])
    self.assertTrue(os.path.isfile(result.table))

  def test_restart_verdict_reasons(self):
    s = CalculationSettings()
    base = calculation.snapshot(water_pair(), s)
    self.assertIsNone(calculation.restart_verdict(base, base))
    self.assertIn("no previous", calculation.restart_verdict(None, base))
    other = calculation.snapshot(water_pair(), CalculationSettings(functional="pbe"))
    self.assertIn("settings", calculation.restart_verdict(base, other))
    far = calculation.snapshot(self.moved(0.05), s)
    self.assertIn("moved by up to 0.50", calculation.restart_verdict(base, far))
    # moving across the cell boundary is a lattice translation, not a move
    wrapped = calculation.snapshot(self.moved(1.0), s)
    self.assertIsNone(calculation.restart_verdict(base, wrapped))

  def test_changed_cell_starts_cold(self):
    with mock.patch.object(process, "run", self.fake_run):
      self.compute()
      bigger = water_pair()
      bigger = P1Cell(((11.0, 0, 0), (0, 10.0, 0), (0, 0, 10.0)), bigger.atoms, bigger.labels,
                      bigger.representatives, bigger.electrons, bigger.masses)
      self.compute(cell=bigger)
    self.assertNotIn("startingpot", self.calls[1][3])

  def test_recommended_cutoffs_and_uspp_keys(self):
    with mock.patch.object(process, "run", self.fake_run):
      self.compute(functional="thfco", family="uspp")
    pw = self.calls[0][3]
    self.assertIn("ecutwfc = 4.7000000000d+01", pw)       # ceil(46.6), largest over O and H
    self.assertIn("ecutrho = 3.2300000000d+02", pw)
    self.assertIn("input_dft = 'XC-000I-000I-199L-000I'", pw)
    self.assertIn("ae_reconstruction = 'matched'", self.xharpy_in)
    self.assertIn("reconstruction_file(1) = './pseudo/O.pbe.uspp.xae'", self.xharpy_in)
    self.assertIn("reconstruction_file(2) = './pseudo/H.pbe.uspp.xae'", self.xharpy_in)

  def test_recommended_ecutrho_is_raised_for_high_resolution(self):
    with mock.patch.object(process, "run", self.fake_run):
      calculation.compute(water_pair(), [(60, 0, 0)], CalculationSettings(),
                          self.toolchain, FakePseudos(self.tmp), self.work, "water")
    need = qe_input.minimum_ecutrho(water_pair(), [(60, 0, 0)])
    rho = float(self.calls[0][3].split("ecutrho = ")[1].split()[0].replace("d", "e"))
    self.assertGreaterEqual(rho, need)

  def test_low_manual_ecutrho_is_rejected_before_running(self):
    with mock.patch.object(process, "run", self.fake_run):
      with self.assertRaises(calculation.CalculationError):
        calculation.compute(water_pair(), [(60, 0, 0)],
                            CalculationSettings(recommended_cutoffs=False, ecutwfc=10, ecutrho=40),
                            self.toolchain, FakePseudos(self.tmp), self.work, "water")
    self.assertEqual(self.calls, [])

  def test_wrong_resolved_functional_is_refused(self):
    def run_with_wrong_xc(cmd, cwd, log_path, env=None, on_output=None, should_stop=None):
      self.fake_run(cmd, cwd, log_path, env, on_output, should_stop)
      with open(log_path, "w") as f:
        f.write("Exchange-correlation= XC\n   (   0   0 101 130   0   0   0)\n")
    with mock.patch.object(process, "run", run_with_wrong_xc):
      with self.assertRaises(calculation.CalculationError):
        self.compute(functional="olyp")

  def test_odd_electron_count_is_refused(self):
    odd = water_pair()
    odd = P1Cell(odd.cell_vectors, odd.atoms, odd.labels, odd.representatives, 21, odd.masses)
    with mock.patch.object(process, "run", self.fake_run):
      with self.assertRaises(calculation.CalculationError):
        self.compute(cell=odd)
    self.assertEqual(self.calls, [])

  def _cell(self, electrons, asu_count):
    pair = water_pair()
    return P1Cell(pair.cell_vectors, pair.atoms, pair.labels, pair.representatives,
                  electrons, pair.masses, asu_count=asu_count)

  def test_unpaired_electrons_per_cell(self):
    s = lambda n: CalculationSettings(spin_mode="unpaired", unpaired_electrons=n)
    self.assertEqual(calculation.unpaired_in_cell(self._cell(20, 2), s(0)), 0)
    self.assertEqual(calculation.unpaired_in_cell(self._cell(22, 2), s(1)), 2)
    self.assertEqual(calculation.unpaired_in_cell(self._cell(21, 2), s(0.5)), 1)
    for electrons, asu, n in ((21, 2, 0), (21, 1, 0.5), (20, 1, 1), (2, 2, 2)):
      with self.assertRaises(calculation.CalculationError):
        calculation.unpaired_in_cell(self._cell(electrons, asu), s(n))
    with self.assertRaisesRegex(calculation.CalculationError, "Unpaired electrons under Spin"):
      calculation.unpaired_in_cell(self._cell(21, 2), CalculationSettings())
    # only the selected mode counts: closed shell ignores a leftover value
    self.assertEqual(calculation.unpaired_in_cell(
      self._cell(20, 2), CalculationSettings(unpaired_electrons=1)), 0)
    with self.assertRaises(SettingsError):
      CalculationSettings(spin_mode="radical").validated()
    with self.assertRaises(SettingsError):
      CalculationSettings(unpaired_electrons=-1).validated()

  def test_open_shell_runs_spin_polarised_and_spin_changes_start_cold(self):
    cell = self._cell(22, 2)
    with mock.patch.object(process, "run", self.fake_run):
      result = self.compute(cell=cell, spin_mode="unpaired", unpaired_electrons=1)
    pw = self.calls[-1][3]
    self.assertIn("nspin = 2", pw)
    self.assertIn("tot_magnetization = 2", pw)
    self.assertEqual(result.unpaired, 2)
    with mock.patch.object(process, "run", self.fake_run):
      self.compute(cell=self._cell(20, 2))
    pw = self.calls[-1][3]
    self.assertNotIn("nspin", pw)
    self.assertNotIn("startingpot", pw)   # the spin changed: no restart

  def test_spin_in_cif_text_and_header(self):
    path = os.path.join(self.tmp, "t.tscb")
    open(path, "wb").close()
    when = datetime.datetime(2026, 12, 21)
    rec = refine_details.record(CalculationSettings(), "pkg", when, path, 2)
    self.assertIn("SPIN:             collinear spin-polarised, 2 unpaired", refine_details.text(rec))
    self.assertIn("The SCF was collinear spin-polarised, 2 unpaired",
                  " ".join(refine_details.report(rec, "t").split()))
    header = dict(l.split(": ", 1) for l in refine_details.header_lines(rec))
    self.assertEqual(refine_details.from_header({k.upper(): v for k, v in header.items()})
                     ["unpaired_electrons"], 2)
    afm = dict(rec, spin="collinear spin-polarised, net 0 unpaired electron(s) per unit cell; "
                         "reversed by -x,-y,-z")
    self.assertIn("SPIN:             collinear spin-polarised, net 0", refine_details.text(afm))
    old = refine_details.record(CalculationSettings(), "pkg", when, path)
    old.pop("unpaired_electrons")
    self.assertIn("SPIN:             closed shell", refine_details.text(old))
    self.assertNotIn("spin-polarised", refine_details.report(old, "t"))

  def _qe_exe(self, content: bytes):
    path = os.path.join(self.tmp, "xharpy-qe.x")
    with open(path, "wb") as f:
      f.write(content)
    self.toolchain = binaries.Toolchain(self.tmp, path, "ps.exe", "oncv.exe")

  def test_dsds_is_refused_by_executables_that_predate_it(self):
    self._qe_exe(b"\0partition_state_file\0")
    with mock.patch.object(process, "run", self.fake_run):
      with self.assertRaises(calculation.CalculationError):
        self.compute(partition="dsds")
    self.assertEqual(self.calls, [])

  def test_dsds_always_uses_model_adps(self):
    self._qe_exe(b"\0dsds_adp_file\0")
    pair = water_pair()
    cell = P1Cell(pair.cell_vectors, pair.atoms, pair.labels, pair.representatives,
                  pair.electrons, pair.masses, tuple(0.02 for _ in pair.labels))
    with mock.patch.object(process, "run", self.fake_run):
      self.compute(cell=cell, partition="dsds")
    self.assertIn("partition = 'dsds'", self.xharpy_in)
    self.assertIn("dsds_adp_file = 'dsds.adp'", self.xharpy_in)
    with open(os.path.join(self.work, "dsds.adp")) as f:
      rows = [l.split()[:2] for l in f if not l.startswith("#")]
    self.assertEqual(rows, [[str(i + 1), "0.020000"] for i in pair.representatives])
    with mock.patch.object(process, "run", self.fake_run):
      self.compute(cell=cell, partition="mbis")
    self.assertNotIn("dsds_adp_file", self.xharpy_in)

  def test_embis_needs_paw(self):
    with self.assertRaises(SettingsError):
      CalculationSettings(partition="embis", family="nc").validated()
    CalculationSettings(partition="embis", family="paw", functional="pbe").validated()

  def test_paw_writes_no_reconstruction_keys(self):
    with mock.patch.object(process, "run", self.fake_run):
      self.compute(family="paw")
    self.assertNotIn("nonpaw_mode", self.xharpy_in)


IDENTITY = ((1, 0, 0, 0, 1, 0, 0, 0, 1), (0.0, 0.0, 0.0))
INVERSION = ((-1, 0, 0, 0, -1, 0, 0, 0, -1), (0.0, 0.0, 0.0))


def centrosymmetric_pair(electrons=20) -> P1Cell:
  """water_pair with its symmetry: images alternate identity / inversion."""
  pair = water_pair()
  atoms = tuple(CellAtom(a.element, a.frac, a.asym_index, i % 2) for i, a in enumerate(pair.atoms))
  return P1Cell(pair.cell_vectors, atoms, pair.labels, pair.representatives, electrons,
                pair.masses, asu_count=2, operations=(IDENTITY, INVERSION),
                operation_labels=("x,y,z", "-x,-y,-z"))


class SpinTest(unittest.TestCase):
  def test_closed_shell_and_aligned(self):
    cell = centrosymmetric_pair()
    s = spin.setup(cell, 0)
    self.assertFalse(s.polarised)
    self.assertEqual([x.name for x in s.species], ["O", "H"])
    s = spin.setup(centrosymmetric_pair(22), 1)
    self.assertEqual((s.polarised, s.tot_magnetization, s.site_moments), (True, 2, False))

  def test_antiferromagnetic_order_splits_species(self):
    cell = centrosymmetric_pair()
    for ops in ("1", "-x,-y,-z", " -X, -Y, -Z "):
      s = spin.setup(cell, 1, "O1 0.5", ops)
      self.assertEqual(s.tot_magnetization, 0)
      self.assertTrue(s.polarised)
      self.assertEqual([(x.name, x.moment) for x in s.species],
                       [("O1", 0.5), ("O2", -0.5), ("H", 0.0)])
      self.assertEqual(list(s.atom_species), [0, 1, 2, 2, 2, 2])
      self.assertIn("reversed by -x,-y,-z", s.description)
    pw = qe_input.pw_input(cell, {"O": "O.UPF", "H": "H.UPF"}, CalculationSettings(), False,
                           s, {"O": 6.0, "H": 1.0})
    self.assertIn("ntyp = 3", pw)
    self.assertIn("tot_magnetization = 0", pw)
    self.assertIn("starting_magnetization(1) = 8.3333333333d-02", pw)
    self.assertIn("starting_magnetization(2) = -8.3333333333d-02", pw)
    self.assertNotIn("starting_magnetization(3)", pw)
    self.assertIn("  O2 ", pw.split("ATOMIC_POSITIONS")[1])
    xin = qe_input.xharpy_input(cell, CalculationSettings(), "h", "t", "s",
                                {"O": "O.xae", "H": "H.xae"}, None, s)
    self.assertIn("reconstruction_file(3) = './pseudo/H.xae'", xin)
    self.assertIn("reconstruction_file(2) = './pseudo/O.xae'", xin)

  def test_broken_symmetry_within_the_asymmetric_unit(self):
    s = spin.setup(centrosymmetric_pair(), 0, "O1 0.5, H1=-0.5")
    self.assertEqual((s.polarised, s.tot_magnetization), (True, 0))
    self.assertEqual([x.name for x in s.species], ["O1", "H1", "H"])

  def test_errors(self):
    cell = centrosymmetric_pair()
    for args in ((0, "", "2"),            # flips without moments
                 (0, "O1 1", "x,y,z"),    # the identity is no element
                 (0, "O1 1", "3"),        # no such operation
                 (0, "O1 1", "x,-y,z"),   # not in the group
                 (0, "X9 1", ""),         # no such atom
                 (0, "O1", ""),           # unpaired token
                 (0, "O1 up", "")):
      with self.assertRaises(spin.SpinError):
        spin.setup(cell, *args)
    with self.assertRaises(spin.SpinError):   # odd electrons, closed shell
      spin.setup(centrosymmetric_pair(21), 0)

  def test_moment_on_a_site_fixed_by_a_flipping_operation_is_refused(self):
    cell = centrosymmetric_pair()
    on_centre = P1Cell(cell.cell_vectors, (CellAtom("O", (0.0, 0.0, 0.0), 0, 0),),
                       ("O1",), (0,), 8, cell.masses, asu_count=2,
                       operations=cell.operations, operation_labels=cell.operation_labels)
    with self.assertRaisesRegex(spin.SpinError, "special position"):
      spin.setup(on_centre, 0, "O1 1", "1")

  def test_magnetic_group_must_be_consistent(self):
    two = ((-1, 0, 0, 0, 1, 0, 0, 0, -1), (0.0, 0.0, 0.0))
    mirror = ((1, 0, 0, 0, -1, 0, 0, 0, 1), (0.0, 0.0, 0.0))
    cell = P1Cell(((5, 0, 0), (0, 5, 0), (0, 0, 5)), (), (), (), 0,
                  operations=(IDENTITY, two, INVERSION, mirror),
                  operation_labels=("x,y,z", "-x,y,-z", "-x,-y,-z", "x,-y,z"))
    spin.check_magnetic_group(cell, [1, 2])     # 2' -1' m: consistent
    spin.check_magnetic_group(cell, [1, 3])     # 2' -1 m'
    with self.assertRaises(spin.SpinError):
      spin.check_magnetic_group(cell, [1])      # 2' alone: 2' x -1 = m must flip
    with self.assertRaises(spin.SpinError):
      spin.check_magnetic_group(cell, [1, 2, 3])


class SymmetryElementTest(unittest.TestCase):
  TWO = ((-1, 0, 0, 0, 1, 0, 0, 0, -1), (0.0, 0.0, 0.0))
  MIRROR = ((1, 0, 0, 0, -1, 0, 0, 0, 1), (0.0, 0.0, 0.0))

  def cell(self, ops, labels, atoms=(), names=("O1",)):
    return P1Cell(((5, 0, 0), (0, 5, 0), (0, 0, 5)), tuple(atoms), names[:len(atoms)],
                  tuple(range(len(atoms))), 8 * len(atoms), asu_count=len(ops),
                  operations=tuple(ops), operation_labels=tuple(labels))

  def test_elements_are_named_in_words(self):
    screw = ((-1, 0, 0, 0, 1, 0, 0, 0, -1), (0.5, 0.5, 0.5))
    glide = ((1, 0, 0, 0, -1, 0, 0, 0, 1), (0.5, 0.5, 0.5))
    centring = ((1, 0, 0, 0, 1, 0, 0, 0, 1), (0.5, 0.5, 0.0))
    self.assertEqual(spin.name(screw), "2(1) screw axis")
    self.assertEqual(spin.name(glide), "glide plane")
    self.assertEqual(spin.name(self.TWO), "2-fold axis")
    self.assertEqual(spin.name(self.MIRROR), "mirror plane")
    self.assertEqual(spin.name(INVERSION), "inversion centre")
    self.assertEqual(spin.name(centring), "centring (1/2, 1/2, 0)")

  def test_p2m_has_two_independent_elements_and_derived_flips(self):
    c = self.cell((IDENTITY, self.TWO, INVERSION, self.MIRROR),
                  ("x,y,z", "-x,y,-z", "-x,-y,-z", "x,-y,z"))
    self.assertEqual(spin.generators(c), [1, 2])
    self.assertEqual([e.symbol for e in spin.elements(c)], ["2", "-1"])
    self.assertEqual(spin.flips_from_generators(c, [1, 2]), [1, 2])   # m keeps them
    self.assertEqual(spin.flips_from_generators(c, [1]), [1, 3])      # 2' and m'
    self.assertTrue(all(e.available for e in spin.elements(c)))

  def test_threefold_axis_is_greyed_out(self):
    three = ((0, -1, 0, 1, -1, 0, 0, 0, 1), (0.0, 0.0, 0.0))
    three2 = ((-1, 1, 0, -1, 0, 0, 0, 0, 1), (0.0, 0.0, 0.0))
    c = self.cell((IDENTITY, three, three2), ("x,y,z", "-y,x-y,z", "-x+y,-x,z"))
    (e,) = spin.elements(c)
    self.assertEqual((e.symbol, e.available), ("3", False))
    self.assertIn("any consistent order", e.reason)
    self.assertIsNone(spin.flips_from_generators(c, [1]))

  def test_element_fixing_a_moment_carrying_atom_is_greyed_out(self):
    on_centre = [CellAtom("O", (0.0, 0.0, 0.0), 0, 0)]
    c = self.cell((IDENTITY, INVERSION), ("x,y,z", "-x,-y,-z"), on_centre)
    self.assertTrue(spin.elements(c)[0].available)
    (e,) = spin.elements(c, {"O1": 1.0})
    self.assertFalse(e.available)
    self.assertEqual(e.reason, "fixes O1 (special position)")
    # on the twofold axis of P2/m only the twofold fixes it: the inversion stays
    # available (reversing it reverses the mirror too, which leaves the atom alone)
    axis = [CellAtom("O", (0.0, 0.3, 0.0), 0, 0)]
    c = self.cell((IDENTITY, self.TWO, INVERSION, self.MIRROR),
                  ("x,y,z", "-x,y,-z", "-x,-y,-z", "x,-y,z"), axis)
    self.assertEqual([e.available for e in spin.elements(c, {"O1": 1.0})], [False, True])

  def test_stale_spin_settings_are_tidied(self):
    # atoms deleted or renamed since the moments were set, a value lost by hand editing
    self.assertEqual(spin.tidy_site_moments("Fe1 4 Fe2 -4 O1 0", ["Fe1", "O1", "Fe3"]),
                     ("Fe1 4", ["Fe2"], []))
    self.assertEqual(spin.tidy_site_moments("fe1 4 Fe2", ["Fe1", "Fe2"]),
                     ("Fe1 4", [], ["Fe2"]))
    self.assertEqual(spin.tidy_site_moments("Fe1 x Fe2 2", ["Fe1", "Fe2"]),
                     ("Fe2 2", [], ["Fe1", "x"]))
    # a reversing element the structure no longer has (space group changed)
    pm1 = self.cell((IDENTITY, INVERSION), ("x,y,z", "-x,-y,-z"))
    self.assertEqual(spin.tidy_generators("-x,-y,-z; x+1/2,y,z", pm1),
                     ("-x,-y,-z", ["x+1/2,y,z"]))
    self.assertEqual(spin.tidy_generators("1", pm1), ("-x,-y,-z", []))
    self.assertEqual(spin.tidy_generators("4", pm1), ("", ["4"]))
    with self.assertRaisesRegex(spin.SpinError, "deleted or renamed"):
      spin.setup(pm1, 0, "Fe9 4")

  def test_cell_moment_follows_the_site_moments(self):
    pm1 = ((IDENTITY, INVERSION), ("x,y,z", "-x,-y,-z"))
    # on the inversion centre the atom occurs once per cell; no per-ASU count is needed
    centre = self.cell(*pm1, atoms=[CellAtom("Fe", (0.5, 0.5, 0.0), 0, 0)], names=("Fe1",))
    self.assertEqual(spin.setup(centre, 0, "Fe1 4").tot_magnetization, 4)
    self.assertEqual(spin.setup(centre, 7, "Fe1 4").tot_magnetization, 4)  # ignored
    general = self.cell(*pm1, atoms=[CellAtom("O", (0.1, 0.2, 0.3), 0, 0),
                                     CellAtom("O", (0.9, 0.8, 0.7), 0, 1)])
    # a starting guess: 2 x 0.7 rounds to the nearest count that fits 16 electrons
    self.assertEqual(spin.setup(general, 0, "O1 0.7").tot_magnetization, 2)
    s = spin.setup(general, 0, "O1 -1")          # all reversed: the same state
    self.assertEqual(s.tot_magnetization, 2)
    self.assertEqual([x.moment for x in s.species], [1.0])
    self.assertEqual(spin.setup(general, 0, "O1 1", "-x,-y,-z").tot_magnetization, 0)
    with self.assertRaisesRegex(spin.SpinError, "need an even count"):
      spin.setup(general, 0, "O1 0.5")             # 1 lies between 0 and 2

  def test_moment_hints(self):
    self.assertIn("Fe(II) octahedral high spin 4, low spin 0", spin.moment_hint("Fe"))
    self.assertIn("4f", spin.moment_hint("Gd"))
    self.assertIn("5f", spin.moment_hint("U"))
    self.assertIn("no atomic datasets", spin.moment_hint("Cm"))
    for closed in ("La", "Lu", "Th"):      # no f moment in their usual states
      self.assertNotIn("datasets", spin.moment_hint(closed))
    self.assertEqual(spin.moment_hint("H"), "")
    for text in spin.MOMENT_HINTS.values():
      self.assertNotIn('"', text)

  def test_anti_centring(self):
    centring = ((1, 0, 0, 0, 1, 0, 0, 0, 1), (0.5, 0.5, 0.0))
    c = self.cell((IDENTITY, centring), ("x,y,z", "x+1/2,y+1/2,z"))
    (e,) = spin.elements(c)
    self.assertEqual((e.symbol, e.available), ("centring", True))
    self.assertEqual(spin.flips_from_generators(c, [1]), [1])


class FunctionalsTest(unittest.TestCase):
  def test_best_first_and_default(self):
    self.assertEqual(functionals.NAMES,
                     ("r2scan", "thfco", "thfc", "th4", "hcth407", "rpbe", "pbemol", "olyp", "pbe"))
    self.assertEqual((CalculationSettings().functional, CalculationSettings().family),
                     ("r2scan", "nc"))
    self.assertEqual(functionals.get("hcth407").label, "HCTH/407")

  def test_input_dft(self):
    self.assertIsNone(functionals.get("pbe").input_dft)
    # the campaign runner's exact strings and expected QE index tuples
    self.assertEqual(functionals.get("olyp").input_dft, "XC-000I-000I-110L-131L")
    self.assertEqual(functionals.get("olyp").xc_ids, (0, 0, 110, 131, 0, 0, 0))
    self.assertEqual(functionals.get("thfc").input_dft, "XC-000I-000I-197L-000I")
    self.assertEqual(functionals.get("thfc").xc_ids, (0, 0, 0, 197, 0, 0, 0))

  def test_r2scan_is_meta_gga_on_nc_only(self):
    f = functionals.get("r2scan")
    self.assertEqual(f.input_dft, "XC-000I-000I-000I-000I-497L-498L")
    self.assertEqual(f.xc_ids, (0, 0, 0, 0, 0, 497, 498))
    CalculationSettings(functional="r2scan", family="nc").validated()
    with self.assertRaises(SettingsError):
      CalculationSettings(functional="r2scan", family="uspp").validated()
    CalculationSettings(functional="hcth407", family="nc").validated()

  def test_oncv_log_cutoffs(self):
    tmp = tempfile.mkdtemp()
    try:
      upf = os.path.join(tmp, "O.pbe.nc.recommended.UPF")
      open(upf, "w").close()
      table = ("    Energy error per electron        Cutoff\n"
               "         Ha          eV             Ha\n"
               "         0.01000     0.27211       12.43\n"
               "         0.00100     0.02721       21.72\n"
               "         0.00010     0.00272       %s\n"
               "         0.00001     0.00027       32.43\n\n")
      with open(upf[:-4] + ".oncv.log", "w") as f:
        f.write(table % "27.78" + table % "36.31")
      wfc, rho = pseudo.suggested_cutoffs(upf)
      self.assertAlmostEqual(wfc, 72.62)
      self.assertAlmostEqual(rho, 4 * 72.62)
    finally:
      shutil.rmtree(tmp)

  def test_resolved_ids_from_qe_log(self):
    log = ("     Exchange-correlation= XC-000I-000I-164L-000I\n"
           "                           (   0   0   0 164   0   0   0)\n")
    self.assertEqual(functionals.resolved_xc_ids(log), (0, 0, 0, 164, 0, 0, 0))
    self.assertIsNone(functionals.resolved_xc_ids("no functional line"))

  def test_upf_cutoffs(self):
    tmp = tempfile.mkdtemp()
    try:
      paths = []
      for e, (w, r) in SUGGESTED.items():
        paths.append(os.path.join(tmp, e + ".UPF"))
        with open(paths[-1], "w") as f:
          f.write(UPF_HEADER % (e, w, r))
      self.assertEqual(pseudo.recommended_cutoffs(paths), (47.0, 323.0))
      with open(paths[0], "w") as f:
        f.write("Suggested minimum cutoff for wavefunctions:  50. Ry\n"
                "Suggested minimum cutoff for charge density: 400. Ry\n")
      self.assertEqual(pseudo.suggested_cutoffs(paths[0]), (50.0, 400.0))
    finally:
      shutil.rmtree(tmp)


class BinariesTest(unittest.TestCase):
  def setUp(self):
    self.tmp = tempfile.mkdtemp()

  def tearDown(self):
    shutil.rmtree(self.tmp)

  def make_zip(self, top="xharpy-qe-0.1.0-abc-windows-x86_64", extra=None):
    path = os.path.join(self.tmp, top + ".zip")
    ext = ".exe" if sys.platform == "win32" else ""
    with zipfile.ZipFile(path, "w") as z:
      for name in binaries.EXECUTABLES:
        z.writestr("%s/bin/%s%s" % (top, name, ext), "x")
      z.writestr(top + "/README.md", "readme")
      for name in extra or ():
        z.writestr(name, "x")
    return path

  def test_unpack_activate_find(self):
    root = os.path.join(self.tmp, "install")
    archive = self.make_zip()
    found = binaries.unpack(archive, root, binaries.sha256_of(archive))
    self.assertEqual(found.name, "xharpy-qe-0.1.0-abc-windows-x86_64")
    self.assertEqual(binaries.find_toolchain(root), found)
    self.assertEqual(binaries.toolchain_at(os.path.join(found.root, "bin")), found)

  def test_supports_finds_option_across_read_blocks(self):
    path = os.path.join(self.tmp, "exe")
    with open(path, "wb") as f:
      f.write(b"x" * ((1 << 22) - 5) + b"dsds_adp_file" + b"y" * 10)
    self.assertTrue(binaries.supports(path, "dsds_adp_file"))
    self.assertFalse(binaries.supports(path, "dsds_tshb_file"))
    self.assertFalse(binaries.supports(os.path.join(self.tmp, "missing"), "dsds_adp_file"))

  def test_bad_checksum(self):
    with self.assertRaises(binaries.InstallError):
      binaries.unpack(self.make_zip(), os.path.join(self.tmp, "i"), "0" * 64)

  def test_path_traversal_is_rejected(self):
    with self.assertRaises(binaries.InstallError):
      binaries.unpack(self.make_zip(extra=["../evil.txt"]), os.path.join(self.tmp, "i"))
    self.assertFalse(os.path.exists(os.path.join(self.tmp, "evil.txt")))

  def test_not_a_package(self):
    path = os.path.join(self.tmp, "other.zip")
    with zipfile.ZipFile(path, "w") as z:
      z.writestr("something/file.txt", "x")
    with self.assertRaises(binaries.InstallError):
      binaries.unpack(path, os.path.join(self.tmp, "i"))


class ProcessTest(unittest.TestCase):
  def test_output_streaming_and_failure(self):
    tmp = tempfile.mkdtemp()
    try:
      seen = []
      process.run([sys.executable, "-c", "print('hello')"], cwd=tmp,
                  log_path=os.path.join(tmp, "log"), on_output=seen.append, poll_interval=0.05)
      self.assertIn("hello", "".join(seen))
      with self.assertRaises(process.ProcessFailed):
        process.run([sys.executable, "-c", "raise SystemExit(3)"], cwd=tmp,
                    log_path=os.path.join(tmp, "log2"), poll_interval=0.05)
      with self.assertRaises(process.Cancelled):
        process.run([sys.executable, "-c", "import time; time.sleep(30)"], cwd=tmp,
                    log_path=os.path.join(tmp, "log3"), should_stop=lambda: True,
                    poll_interval=0.05)
    finally:
      shutil.rmtree(tmp, ignore_errors=True)


class PhilTest(unittest.TestCase):
  def test_parses_with_libtbx(self):
    sources = os.environ.get("OLEX2_CCTBX_SOURCES", r"D:/olex2-xh-qe/cctbx/cctbx_sources")
    if not os.path.isdir(sources):
      self.skipTest("no cctbx sources; set OLEX2_CCTBX_SOURCES")
    sys.path.insert(0, sources)
    try:
      from libtbx import phil
    except ImportError:
      self.skipTest("libtbx not importable")
    finally:
      sys.path.remove(sources)
    path = os.path.join(os.path.dirname(__file__), "..", "plugin-XHARPyQE", "xharpyqe.phil")
    with open(path) as f:
      scope = phil.parse(f.read())
    params = scope.extract()
    self.assertEqual(params.snum.xharpyqe.functional, CalculationSettings().functional)
    self.assertEqual(params.snum.xharpyqe.family, CalculationSettings().family)
    undocumented = [d.full_path() for d in scope.all_definitions() if not d.object.help]
    self.assertEqual(undocumented, [])


class RefineDetailsTest(unittest.TestCase):
  def setUp(self):
    self.tmp = tempfile.mkdtemp()
    self.table = os.path.join(self.tmp, "x.tscb")
    with open(self.table, "wb") as f:
      f.write(b"table computed by XHARPy-QE")

  def tearDown(self):
    shutil.rmtree(self.tmp)

  def details(self, **settings):
    record = refine_details.record(CalculationSettings(**settings), "xharpy-qe-0.1.0",
                                   datetime.datetime(2026, 10, 21, 15, 0), self.table)
    path = self.table + ".xhqe.json"   # through the file, as the CIF writer reads it
    refine_details.save(path, record)
    return refine_details.text(refine_details.load(path))

  def test_record_does_not_describe_a_table_rewritten_by_another_source(self):
    self.details()
    data = refine_details.load(self.table + ".xhqe.json")
    self.assertTrue(refine_details.describes(data, self.table))
    with open(self.table, "wb") as f:
      f.write(b"table written later by NoSpherA2 itself")
    self.assertFalse(refine_details.describes(data, self.table))

  def test_header_lines_carry_the_record(self):
    # the table's own header describes it once it is away from its .xhqe.json
    # (NoSpherA2's history); the header readers return the keys upper-cased
    record = refine_details.record(
      CalculationSettings(functional="hcth407", family="uspp", ecutwfc=47.0, ecutrho=323.0,
                          partition="mbis", kpoints=(2, 2, 1)),
      "xharpy-qe-0.1.0", datetime.datetime(2026, 10, 21, 15, 0), self.table)
    lines = refine_details.header_lines(record)
    self.assertTrue(all(l.startswith("NSA2_XHARPY.") for l in lines))
    header = dict((k.strip().upper(), v.strip()) for k, v in (l.split(":", 1) for l in lines))
    back = refine_details.from_header(header)
    for key in ("package", "date", "functional", "family", "ecutwfc", "ecutrho",
                "kpoints", "partition", "accuracy_mode"):
      self.assertEqual(back[key], record[key], key)
    self.assertEqual(refine_details.text(back), refine_details.text(record))

  def test_header_gamma_point_and_no_header(self):
    record = refine_details.fields(CalculationSettings(), "p", datetime.datetime(2026, 1, 1))
    header = dict((k.upper(), v.strip()) for k, v in
                  (l.split(":", 1) for l in refine_details.header_lines(record)))
    self.assertEqual(header["NSA2_XHARPY.KPOINTS"], "gamma")
    self.assertIsNone(refine_details.from_header(header)["kpoints"])
    self.assertEqual(refine_details.from_header({"NSA2_SOURCE": "ORCA 6.1"}), {})

  def test_rehash_after_the_header_was_written(self):
    record = refine_details.record(CalculationSettings(), "p", datetime.datetime(2026, 1, 1),
                                   self.table)
    with open(self.table, "ab") as f:
      f.write(b" + header")
    self.assertFalse(refine_details.describes(record, self.table))
    self.assertTrue(refine_details.describes(refine_details.rehash(record, self.table), self.table))

  def test_cif_text_field_describes_the_run(self):
    text = self.details(functional="hcth407", family="uspp", ecutwfc=47.0, ecutrho=323.0,
                        partition="mbis", kpoints=(2, 2, 1))
    self.assertTrue(text.startswith(";\n") and text.endswith("\n;\n"))
    for expected in ("XHARPy-QE xharpy-qe-0.1.0", "FUNCTIONAL:       HCTH/407",
                     "Ultrasoft pseudopotentials, PSLibrary", "47 Ry (wavefunction), 323 Ry (density)",
                     "Monkhorst-Pack grid 2 x 2 x 1", "PARTITIONING:     MBIS",
                     "Boese and N. C. Handy", "Verstraelen", "Dal Corso", "Lehtola",
                     "IUCrJ 9, 286-297 (2022). doi:10.1107/S2052252522001385"):
      self.assertIn(expected, text)
    self.assertNotIn("\n;", text[2:-3])   # no premature end of the text field

  def test_pbe_needs_no_libxc_citation(self):
    self.assertNotIn("Lehtola", self.details(functional="pbe", family="paw", ecutwfc=40.0))

  def test_cif_text_is_ascii(self):
    for family in ("nc", "uspp", "paw"):
      self.details(functional="pbe" if family != "nc" else "r2scan", family=family).encode("ascii")

  def report(self, **settings):
    record = refine_details.record(CalculationSettings(**settings), "xharpy-qe-0.1.0",
                                   datetime.datetime(2026, 10, 21, 15, 0), self.table)
    return refine_details.report(record, "epoxide")

  def test_report_cites_every_reference_and_lists_every_citation(self):
    import re
    for settings in (dict(), dict(functional="pbe", family="paw", partition="hirshfeld"),
                     dict(functional="olyp", family="uspp", partition="mbis", kpoints=(2, 2, 1))):
      text = self.report(ecutwfc=40.0, ecutrho=200.0, **settings)
      methods = " ".join(text.split("METHODS")[1].split("REFERENCES")[0].split())
      references = text.split("REFERENCES")[1].split("BIBTEX")[0]
      bib = text.split("BIBTEX")[1]
      cited = {k.strip() for group in re.findall(r"\[([A-Za-z0-9, ]+)\]", methods)
               for k in group.split(",")}
      listed = set(re.findall(r"^\[([A-Za-z0-9]+)\]", references, re.M))
      bib_keys = set(re.findall(r"@article\{([A-Za-z0-9]+),", bib))
      self.assertEqual(cited, listed, settings)
      self.assertEqual(listed, bib_keys, settings)
      self.assertEqual(bib.count("{"), bib.count("}"))
    self.assertIn("Quantum ESPRESSO [Giannozzi2009, Giannozzi2017]", methods)

  def test_report_describes_the_options(self):
    text = self.report(functional="olyp", family="uspp", partition="mbis", kpoints=(2, 2, 1),
                       ecutwfc=47.0, ecutrho=323.0)
    for expected in ("OLYP functional", "Libxc", "ultrasoft pseudopotentials generated from "
                     "PSLibrary", "47 Ry for the", "2 x 2 x 1 Monkhorst-Pack",
                     "minimal basis iterative stockholder", "Handy and A. J. Cohen",
                     "C. Lee, W. Yang and R. G. Parr", "@article{Lee1988"):
      self.assertIn(expected, " ".join(text.split()))


class CitationDataTest(unittest.TestCase):
  def test_every_reference_is_complete(self):
    from xhqe import citations
    for key, d in citations.DATA.items():
      for field in ("authors", "title", "journal", "abbrev", "volume", "pages", "year", "doi"):
        self.assertTrue(d[field], (key, field))
      self.assertTrue(d["doi"].startswith("10."), key)
    self.assertEqual(citations.plain("hirshfeld"),
                     "F. L. Hirshfeld, Theor. Chim. Acta 44, 129–138 (1977). doi:10.1007/BF00549096")

  def test_every_functional_reference_exists(self):
    from xhqe import citations
    for f in functionals.CATALOGUE:
      self.assertTrue(f.references, f.name)
      for key in f.references:
        self.assertIn(key, citations.DATA)


class FamilyTest(unittest.TestCase):
  def test_functional_list_follows_the_pseudopotentials(self):
    self.assertEqual(functionals.for_family("nc")[0].name, "r2scan")
    self.assertNotIn("r2scan", [f.name for f in functionals.for_family("uspp")])
    self.assertEqual(functionals.compatible("r2scan", "uspp"), "thfco")
    self.assertEqual(functionals.compatible("hcth407", "paw"), "hcth407")

  def test_description_uses_gui_names(self):
    text = "\n".join(settings.describe(CalculationSettings(family="uspp", functional="hcth407")))
    self.assertIn("Atomic datasets: Ultrasoft", text)
    self.assertIn("Functional: HCTH/407", text)
    self.assertIn("Partition: Hirshfeld", text)


if __name__ == "__main__":
  unittest.main()
