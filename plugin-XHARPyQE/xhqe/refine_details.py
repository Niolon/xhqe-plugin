"""How a table was computed: the CIF entry and the citations file.

Both are built from the record written next to each table (record()), so they
describe the calculation that produced the table, not whatever the GUI shows
later. text() is the _olex2_refine_details CIF field (ASCII); report() is the
methods paragraph (cited by BibTeX key) with plain-text and BibTeX references written after every
calculation.
"""
from __future__ import annotations

import datetime
import hashlib
import json
import os
from typing import List

from . import citations, functionals
from .pseudo import effective_quality
from .settings import ACCURACY_CHOICES, PARTITION_CHOICES, CalculationSettings

ATOMIC_DATASETS = {   # CIF wording
  "nc": ("Norm-conserving pseudopotentials, ONCVPSP with SPMS recipes, PBE,\n"
         "                     matched all-electron reconstruction"),
  "uspp": ("Ultrasoft pseudopotentials, PSLibrary, PBE,\n"
           "                     matched all-electron reconstruction"),
  "paw": "PAW datasets, PSLibrary, PBE",
}


def _sha256(path: str) -> str:
  h = hashlib.sha256()
  with open(path, "rb") as f:
    for block in iter(lambda: f.read(1 << 20), b""):
      h.update(block)
  return h.hexdigest()


def describes(data: dict, table: str) -> bool:
  """True when the record belongs to exactly this table file.

  Another source (NoSpherA2 itself) may later write a table of the same name;
  the stale record must then not describe it.
  """
  return os.path.isfile(table) and data.get("table_sha256") == _sha256(table)


def record(settings: CalculationSettings, package: str, when: datetime.datetime,
           table: str, unpaired: int = 0, spin: str = "", recipes: str = "") -> dict:
  """What the CIF needs to know about one table calculation (settings as used)."""
  return {
    "table_sha256": _sha256(table),
    **fields(settings, package, when, unpaired, spin, recipes),
  }


def rehash(data: dict, table: str) -> dict:
  """The record for a table rewritten since (its header extended)."""
  return dict(data, table_sha256=_sha256(table))


# The same record in the table's own header, as NSA2_XHARPY.<key>: value lines,
# so that a table copied away from its record (NoSpherA2's history, the runs
# block) still says how it was made.
HEADER_PREFIX = "NSA2_XHARPY."
_HEADER_KEYS = ("package", "date", "functional", "family", "dataset_quality", "recipes",
                "ecutwfc", "ecutrho", "kpoints", "partition", "accuracy_mode",
                "unpaired_electrons", "spin")


def header_lines(data: dict) -> List[str]:
  out = []
  for key in _HEADER_KEYS:
    value = data.get(key)
    if key == "kpoints":
      value = " ".join(str(k) for k in value) if value else "gamma"
    if value is not None and str(value).strip():
      out.append("%s%s: %s" % (HEADER_PREFIX, key, value))
  return out


def from_header(header: dict) -> dict:
  """The record from a table header ({KEY: value}, keys upper-cased as the
  header readers return them); {} when the table carries none."""
  prefix = HEADER_PREFIX.upper()
  found = dict((k[len(prefix):].lower(), v) for k, v in header.items()
               if k.upper().startswith(prefix))
  if not found.get("functional"):
    return {}
  data = dict(found)
  for key in ("ecutwfc", "ecutrho"):
    try:
      data[key] = float(found.get(key, 0))
    except ValueError:
      data[key] = 0.0
  try:
    data["unpaired_electrons"] = int(found.get("unpaired_electrons", 0))
  except ValueError:
    data["unpaired_electrons"] = 0
  k = str(found.get("kpoints", "gamma")).split()
  data["kpoints"] = [int(x) for x in k] if k and k[0].isdigit() else None
  data.setdefault("package", "?")
  data.setdefault("date", "?")
  return data


def fields(settings: CalculationSettings, package: str, when: datetime.datetime,
           unpaired: int = 0, spin: str = "", recipes: str = "") -> dict:
  """`unpaired`: unpaired electrons of the whole cell; `spin`: the spin state as
  spin.SpinSetup describes it (site moments, reversing operations); `recipes`:
  the atomic dataset recipe of each element ('O O-n-kjpaw_psl.1.0.0; H ...')."""
  return {
    "package": package,
    "date": when.strftime("%Y-%m-%d %H:%M:%S"),
    "functional": settings.functional,
    "family": settings.family,
    "dataset_quality": effective_quality(settings.family, settings.dataset_quality),
    "recipes": recipes,
    "ecutwfc": settings.ecutwfc,
    "ecutrho": settings.ecutrho,
    "kpoints": list(settings.kpoints) if settings.kpoints else None,
    "partition": settings.partition,
    "accuracy_mode": settings.accuracy_mode,
    "unpaired_electrons": unpaired,
    "spin": spin,
  }


def save(path: str, data: dict) -> None:
  with open(path, "w", encoding="utf-8") as f:
    json.dump(data, f, indent=1)


def load(path: str) -> dict:
  with open(path, encoding="utf-8") as f:
    return json.load(f)


def _keys(data: dict, olex2: bool = False) -> List[str]:
  return citations.keys_for(data["functional"], data["family"], data["partition"], olex2)


def _kpoints(data: dict, cif: bool) -> str:
  if not data.get("kpoints"):
    return "Gamma point" if cif else "the Gamma point only"
  grid = " x ".join(str(k) for k in data["kpoints"])
  return ("Monkhorst-Pack grid %s" if cif else "a %s Monkhorst-Pack k-point grid") % grid


def _spin(data: dict) -> str:
  """CIF wording. Records from before spin support have no entry: they were closed-shell."""
  if data.get("spin"):
    return data["spin"]
  n = int(data.get("unpaired_electrons") or 0)
  if not n:
    return "closed shell"
  return "collinear spin-polarised, %d unpaired electron(s) per unit cell" % n


def _quality(data: dict) -> str:
  return data.get("dataset_quality") or "recommended"


def text(data: dict) -> str:
  """CIF text field (semicolon-delimited) for _olex2_refine_details."""
  functional = functionals.get(data["functional"])
  lines = [
    "Refinement using NoSpherA2, an implementation of",
    "NOn-SPHERical Atom-form-factors in Olex2, with",
    "aspherical atomic form factors calculated by XHARPy-QE.",
    "",
    "The electron density of the complete unit cell is calculated",
    "by periodic plane-wave DFT with Quantum ESPRESSO, at the",
    "geometry of the current model. It is partitioned into atomic",
    "densities, whose Fourier transforms are the atomic form",
    "factors of the asymmetric-unit atoms.",
    "",
    "The following options were used:",
    "   SOFTWARE:         XHARPy-QE %s" % data["package"],
    "   FUNCTIONAL:       %s" % functional.label,
    "   ATOMIC DATASETS:  %s" % ATOMIC_DATASETS[data["family"]],
  ]
  if _quality(data) != "recommended":
    lines.append("   QUALITY:          PSLibrary %s quality" % _quality(data))
  if data.get("recipes"):
    lines += ["   RECIPES:          " + "\n                     ".join(
      _wrap(data["recipes"], 78 - 21).split("\n"))]
  lines += [
    "   CUTOFFS:          %.0f Ry (wavefunction), %.0f Ry (density)"
    % (data["ecutwfc"], data["ecutrho"]),
    "   K-POINTS:         %s" % _kpoints(data, cif=True),
    "   SPIN:             %s" % _spin(data),
    "   PARTITIONING:     %s" % dict(PARTITION_CHOICES)[data["partition"]],
    "   ACCURACY:         %s" % dict(ACCURACY_CHOICES)[data["accuracy_mode"]],
  ]
  if data["partition"] == "dsds":
    lines.append("   DSDS ADPs:        U_iso/U_eq of the current model")
  lines += [
    "   DATE:             %s" % data["date"],
    "",
    "Please cite:",
  ]
  lines += ["   " + citations.to_ascii(citations.plain(k)) for k in _keys(data)]
  return ";\n" + "\n".join(lines) + "\n;\n"


def _wrap(paragraph: str, width: int = 78) -> str:
  out, line = [], ""
  for word in paragraph.split():
    if line and len(line) + 1 + len(word) > width:
      out.append(line)
      line = word
    else:
      line = (line + " " + word).strip()
  return "\n".join(out + [line])


def report(data: dict, structure: str) -> str:
  """Methods paragraph, plain-text references and BibTeX, for copying.

  Citations use the BibTeX keys, so they map onto the reader's own numbering.
  """
  keys = _keys(data, olex2=True)
  cite = citations.cite

  functional = functionals.get(data["functional"])
  if functional.input_dft:
    xc = "the %s functional %s as implemented in Libxc %s" % (
      functional.label, cite(*functional.references), cite("libxc"))
  else:
    xc = "the %s functional %s" % (functional.label, cite(*functional.references))
  datasets = {
    "nc": "norm-conserving pseudopotentials generated with ONCVPSP %s from the SPMS "
          "recipes %s for PBE, with a matched all-electron reconstruction"
          % (cite("oncvpsp"), cite("spms")),
    "uspp": "ultrasoft pseudopotentials generated from PSLibrary %s for PBE, with a "
            "matched all-electron reconstruction" % cite("pslibrary"),
    "paw": "PAW datasets generated from PSLibrary %s for PBE" % cite("pslibrary"),
  }[data["family"]]
  tier = ("%s-quality " % _quality(data)
          if data["family"] != "nc" and _quality(data) != "recommended" else "")
  names = [entry.split()[-1] for entry in str(data.get("recipes") or "").split(";") if entry.strip()]
  if names:
    datasets += " (%srecipes %s)" % (tier, ", ".join(names))
  elif tier:
    datasets += " (%srecipes)" % tier
  partition = {
    "hirshfeld": "Hirshfeld partitioning %s with spherical pro-atom densities" % cite("hirshfeld"),
    "mbis": "the minimal basis iterative stockholder (MBIS) method %s" % cite("mbis"),
    "embis": "the ellipsoidal MBIS (EMBIS) method %s on the all-electron density" % cite("embis"),
    "embis_fixed_core": "fixed-core EMBIS, i.e. the ellipsoidal MBIS method %s applied to the "
                        "valence density with an analytic frozen core" % cite("embis"),
    "dsds": "DSDS partitioning, which represents the symmetry-equivalent atoms in a fixed "
            "centred Gaussian/Slater spherical-harmonic basis fitted over the requested "
            "reflections, weighted with the isotropic displacement parameters of the "
            "current model",
  }[data["partition"]]
  spin = ("" if _spin(data) == "closed shell" else
          " The SCF was %s; the total density of both spin channels was partitioned."
          % _spin(data))
  methods = (
    "Aspherical atomic form factors were calculated with XHARPy-QE %s (%s) and used in a "
    "Hirshfeld atom refinement with NoSpherA2 %s in Olex2 %s. The electron density of the "
    "complete unit cell was calculated by periodic plane-wave density functional theory "
    "with Quantum ESPRESSO %s, using %s, %s, plane-wave cutoffs of %.0f Ry for the "
    "wavefunctions and %.0f Ry for the density, and %s.%s The density was partitioned into "
    "atomic densities by %s (XHARPy-QE accuracy mode '%s'), and the atomic form factors "
    "were obtained as the Fourier transforms of the atomic densities."
    % (cite("xharpy"), data["package"], cite("nospherA2"), cite("olex2"),
       cite("qe2009", "qe2017"), xc, datasets, data["ecutwfc"], data["ecutrho"],
       _kpoints(data, cif=False), spin, partition, data["accuracy_mode"]))
  rule = "=" * 78
  return "\n".join([
    "XHARPy-QE: methods text and references for %s" % structure,
    "Table computed %s with %s" % (data["date"], data["package"]),
    rule, "", "METHODS", "", _wrap(methods), "",
    "REFERENCES", "", citations.keyed(keys), "",
    "BIBTEX", "", "\n\n".join(citations.bibtex(k) for k in keys), "",
  ])
