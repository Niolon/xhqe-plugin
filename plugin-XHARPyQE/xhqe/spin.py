"""The spin state of a calculation, from the settings and the P1 cell.

Three cases, all collinear (QE nspin = 2) and all partitioning the total
density of both spin channels:

  closed shell      unpaired_electrons = 0 and no site moments: nspin = 1
  aligned moments   unpaired_electrons per asymmetric unit, the same in every
                    asymmetric unit (ferromagnetic); QE fixes the cell moment
                    with tot_magnetization and needs no starting guess
  site moments      signed starting moments on asymmetric-unit atoms, e.g.
                    "Cu1 1 Cu2 -1" for a broken-symmetry pair, optionally
                    reversed by chosen independent symmetry elements (the
                    generators of the space group); the reversal of every other
                    operation follows, giving a k = 0 magnetic space group in
                    the conventional cell, anti-centring included. Elements
                    that no consistent order can reverse, or that fix a
                    moment-carrying atom on a special position, are unavailable

With site moments, the atoms are split into QE species by their starting
moment (Cu1, Cu2: same pseudopotential, starting_magnetization +-), and the
cell moment is still fixed: unpaired_electrons times (non-flipped - flipped
asymmetric units), which is 0 for any antiparallel order. QE then finds the
symmetry of the split species only; the total density keeps the full
symmetry, so one table column per asymmetric-unit atom stays valid.

Magnetic cells larger than the unit cell (k != 0) are not covered.
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

from .crystal import P1Cell

TOLERANCE = 1e-4   # fractional coordinates


class SpinError(ValueError):
  pass


@dataclass(frozen=True)
class Species:
  name: str          # QE label, at most 3 characters (Cu, Cu1, Cu2 ...)
  element: str
  moment: float      # starting moment in Bohr magnetons per atom; 0 = unpolarised


@dataclass(frozen=True)
class SpinSetup:
  polarised: bool                    # nspin = 2
  tot_magnetization: int             # unpaired electrons of the cell
  species: Tuple[Species, ...]       # in order of first appearance
  atom_species: Tuple[int, ...]      # index into species, one per cell atom
  description: str                   # for the console, the CIF and the record

  @property
  def site_moments(self) -> bool:
    return any(s.moment for s in self.species)


# Spin-only starting moments (unpaired electrons, Bohr magnetons) of common
# oxidation and spin states, for the hint on each moment field. DFT moments come
# out smaller where the bonding is covalent; these are only starting guesses.
MOMENT_HINTS = {
  "Ti": "Ti(III) 1; Ti(IV) 0",
  "V": "V(II) 3; V(III) 2; V(IV) 1; V(V) 0",
  "Cr": "Cr(II) high spin 4, low spin 2; Cr(III) 3",
  "Mn": "Mn(II) high spin 5, low spin 1; Mn(III) high spin 4, low spin 2; Mn(IV) 3",
  "Fe": "Fe(II) high spin 4, low spin 0; Fe(III) high spin 5, low spin 1",
  "Co": "Co(II) high spin 3, low spin 1; Co(III) low spin 0, high spin 4",
  "Ni": "Ni(II) octahedral 2, square planar 0; Ni(III) 1",
  "Cu": "Cu(II) 1; Cu(I) 0",
  "Zn": "Zn(II) 0",
  "Nb": "Nb(IV) 1; Nb(V) 0",
  "Mo": "Mo(III) 3; Mo(IV) 2; Mo(V) 1; Mo(VI) 0",
  "Tc": "Tc(IV) 3",
  "Ru": "Ru(II) 0; Ru(III) 1 (low spin)",
  "Rh": "Rh(II) 1; Rh(I), Rh(III) 0",
  "Pd": "Pd(II) 0; Pd(III) 1",
  "Ag": "Ag(II) 1; Ag(I) 0",
  "W": "W(V) 1; W(VI) 0",
  "Re": "Re(IV) 3; Re(VI) 1",
  "Os": "Os(III) 1; Os(II) 0",
  "Ir": "Ir(IV) 1; Ir(III) 0",
  "Pt": "Pt(II), Pt(IV) 0; Pt(III) 1",
  "Au": "Au(II) 1; Au(I), Au(III) 0",
  "Ce": "Ce(III) 1; Ce(IV) 0",
  "Pr": "Pr(III) 2",
  "Nd": "Nd(III) 3",
  "Sm": "Sm(III) 5",
  "Eu": "Eu(II) 7; Eu(III) 6",
  "Gd": "Gd(III) 7",
  "Tb": "Tb(III) 6",
  "Dy": "Dy(III) 5",
  "Ho": "Ho(III) 4",
  "Er": "Er(III) 3",
  "Tm": "Tm(III) 2",
  "Yb": "Yb(III) 1",
  "U": "U(IV) 2; U(VI) 0",
  "C": "organic radical: about 0.3 to 1 on the carbon atoms carrying it",
  "N": "nitroxide about 0.5 (rest on O); verdazyl or aminyl about 0.3 to 1",
  "O": "O2 triplet 1 per O; nitroxide about 0.5; superoxide 0.5 per O",
  "S": "thiyl radical about 1",
}
LANTHANIDES = ("Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb")


def moment_hint(element: str) -> str:
  """Common spin-only moments of an element, as a one-line hint; '' if none."""
  text = MOMENT_HINTS.get(element, "")
  if text and element in LANTHANIDES:
    text += " (4f moment: needs an atomic dataset with 4f in the valence)"
  return text


def parse_site_moments(text: str, labels: Sequence[str]) -> Dict[str, float]:
  """'Cu1 1 Cu2 -1' or 'Cu1=1, Cu2=-1' -> {label: moment}."""
  tokens = re.split(r"[\s,;=:]+", str(text or "").strip())
  tokens = [t for t in tokens if t]
  if len(tokens) % 2:
    raise SpinError("Site moments must be pairs of an atom label and a moment, "
                    "such as 'Cu1 1 Cu2 -1'")
  known = {l.lower(): l for l in labels}
  moments: Dict[str, float] = {}
  for label, value in zip(tokens[::2], tokens[1::2]):
    if label.lower() not in known:
      raise SpinError("Site moments: no atom %s in the model" % label)
    try:
      moment = float(value)
    except ValueError:
      raise SpinError("Site moments: %r is not a number (atom %s)" % (value, label))
    moments[known[label.lower()]] = moment
  return moments


def _normalise_xyz(text: str) -> str:
  return re.sub(r"\s+", "", text).lower()


def _apply(op, x):
  r, t = op
  return tuple(sum(r[3 * i + j] * x[j] for j in range(3)) + t[i] for i in range(3))


def _same_site(x, y) -> bool:
  return all(abs((a - b) - round(a - b)) < TOLERANCE for a, b in zip(x, y))


def _product_index(ops, i: int, j: int) -> int:
  """Index of op_i * op_j, compared by their action on a general point."""
  probe = (0.1234, 0.2345, 0.3456)
  target = _apply(ops[i], _apply(ops[j], probe))
  for k, op in enumerate(ops):
    if _same_site(_apply(op, probe), target):
      return k
  raise SpinError("The space group operations are not closed under multiplication")


def check_magnetic_group(cell: P1Cell, flipped: Sequence[int]) -> None:
  """The flipped operations must form the coset of an index-2 subgroup: the
  spin sign has to be a homomorphism of the space group onto +-1."""
  ops = cell.operations
  flips = set(flipped)
  if not ops:
    raise SpinError("No symmetry operations known for this structure")
  identity = next((k for k, op in enumerate(ops)
                   if _same_site(_apply(op, (0.1234, 0.2345, 0.3456)), (0.1234, 0.2345, 0.3456))), 0)
  if identity in flips:
    raise SpinError("The identity cannot reverse the spins")
  for i in range(len(ops)):
    for j in range(len(ops)):
      k = _product_index(ops, i, j)
      if ((i in flips) != (j in flips)) != (k in flips):
        raise SpinError(
          "These reversing operations are not a consistent magnetic order: "
          "%s times %s gives %s, which must %sreverse the spins too. Flip exactly half the "
          "operations, closed under multiplication." % (
            cell.operation_labels[i], cell.operation_labels[j], cell.operation_labels[k],
            "" if (i in flips) != (j in flips) else "not "))


PROBE = (0.1234, 0.2345, 0.3456)


def _identity(cell: P1Cell) -> int:
  return next((k for k, op in enumerate(cell.operations)
               if _same_site(_apply(op, PROBE), PROBE)), 0)


def generators(cell: P1Cell) -> List[int]:
  """Independent symmetry elements: a minimal generating set of the space group
  (modulo lattice translations, centring included), taken greedily in the
  cctbx operation order, so it is the same every time for the same structure."""
  ops = cell.operations
  if not ops:
    return []
  reached = {_identity(cell)}
  found: List[int] = []
  for k in range(len(ops)):
    if k in reached:
      continue
    found.append(k)
    frontier = list(reached)
    while frontier:   # close the group generated so far
      new = []
      for i in frontier:
        for g in found:
          for j in (_product_index(ops, i, g), _product_index(ops, g, i)):
            if j not in reached:
              reached.add(j)
              new.append(j)
      frontier = new
  return found


def flips_from_generators(cell: P1Cell, flipped: Sequence[int]) -> Optional[List[int]]:
  """Every operation that reverses the spins when exactly the generators
  `flipped` do (the sign is a homomorphism onto +-1), or None when that choice
  is inconsistent (e.g. reversing a threefold axis)."""
  ops = cell.operations
  gens = generators(cell)
  sign = {_identity(cell): False}
  frontier = list(sign)
  while frontier:
    new = []
    for i in frontier:
      for g in gens:
        j = _product_index(ops, i, g)
        value = sign[i] != (g in flipped)
        if j not in sign:
          sign[j] = value
          new.append(j)
        elif sign[j] != value:
          return None
    frontier = new
  return sorted(k for k, v in sign.items() if v)


def _stabiliser_of_moments(cell: P1Cell, moments: Dict[str, float]) -> Dict[int, List[str]]:
  """Operation -> labels of moment-carrying atoms it maps onto themselves
  (identity excluded): those operations cannot reverse the spins."""
  fixed: Dict[int, List[str]] = {}
  identity = _identity(cell)
  for index, label in enumerate(cell.labels):
    if not moments.get(label):
      continue
    x0 = cell.atoms[cell.representatives[index]].frac
    for k, op in enumerate(cell.operations):
      if k != identity and _same_site(_apply(op, x0), x0):
        fixed.setdefault(k, []).append(label)
  return fixed


@dataclass(frozen=True)
class Element:
  index: int          # into cell.operations
  label: str          # x,y,z
  symbol: str         # 2, -1, m, 3, centring ...
  name: str           # in words: "2(1) screw axis", "inversion centre" ...
  available: bool     # some consistent order reverses it with the current moments
  reason: str         # why not, when unavailable


def symbol(op) -> str:
  """Hermann-Mauguin-like name of the rotation part (screws and glides are
  named by their rotation part); pure translations are centrings."""
  r, t = op
  det = (r[0] * (r[4] * r[8] - r[5] * r[7]) - r[1] * (r[3] * r[8] - r[5] * r[6])
         + r[2] * (r[3] * r[7] - r[4] * r[6]))
  trace = int(round(r[0] + r[4] + r[8]))
  if det > 0:
    name = {3: "1", -1: "2", 0: "3", 1: "4", 2: "6"}.get(trace, "?")
    if name == "1":
      return "centring" if any(abs(v - round(v)) > TOLERANCE for v in t) else "1"
    return name
  return {-3: "-1", 1: "m", 0: "-3", -1: "-4", -2: "-6"}.get(trace, "?")


def _matmul(a, b):
  return tuple(sum(a[3 * i + k] * b[3 * k + j] for k in range(3)) for i in range(3) for j in range(3))


def _fraction(v: float) -> str:
  v = v - math.floor(v + TOLERANCE)
  for d in (2, 3, 4, 6):
    if abs(v * d - round(v * d)) < TOLERANCE:
      return "%d/%d" % (round(v * d), d) if round(v * d) else "0"
  return "%.3f" % v


def name(op) -> str:
  """The symmetry element in words, with screw and glide components (the
  intrinsic translation, averaged over the powers of the rotation part)."""
  r, t = op
  s = symbol(op)
  if s == "centring":
    return "centring (%s)" % ", ".join(_fraction(v) for v in t)
  order, power = 1, r
  identity = (1, 0, 0, 0, 1, 0, 0, 0, 1)
  while tuple(int(round(v)) for v in power) != identity and order < 6:
    power = _matmul(power, r)
    order += 1
  intrinsic, rk = [0.0, 0.0, 0.0], identity
  for _ in range(order):
    for i in range(3):
      intrinsic[i] += sum(rk[3 * i + j] * t[j] for j in range(3)) / order
    rk = _matmul(rk, r)
  shifted = any(abs(v - round(v)) > TOLERANCE for v in intrinsic)
  if s == "-1":
    return "inversion centre"
  if s == "m":
    return "glide plane" if shifted else "mirror plane"
  if s in ("2", "3", "4", "6"):
    if not shifted:
      return "%s-fold axis" % s
    n = int(s)
    k = max(round(abs(v) * n) % n for v in intrinsic)
    return "%s(%d) screw axis" % (s, k)
  return "%s axis" % s


def elements(cell: P1Cell, moments: Optional[Dict[str, float]] = None) -> List[Element]:
  """The independent symmetry elements, each marked available when at least
  one consistent magnetic order reverses it without reversing an operation
  that fixes a moment-carrying atom (a special position)."""
  gens = generators(cell)
  fixed = _stabiliser_of_moments(cell, moments or {})
  orders = []
  for mask in range(1 << len(gens)):
    chosen = [g for b, g in enumerate(gens) if mask >> b & 1]
    flips = flips_from_generators(cell, chosen)
    if flips is not None:
      orders.append((set(chosen), set(flips)))
  out = []
  for g in gens:
    consistent = [(c, f) for c, f in orders if g in c]
    allowed = [(c, f) for c, f in consistent if not any(k in f for k in fixed)]
    if allowed:
      reason = ""
    elif not consistent:
      reason = "cannot reverse the spins in any consistent order"
    else:
      blocked = sorted({l for c, f in consistent for k in f if k in fixed for l in fixed[k]})
      reason = "fixes " + ", ".join(blocked) + " (special position)"
    out.append(Element(g, cell.operation_labels[g] if cell.operation_labels else str(g),
                       symbol(cell.operations[g]), name(cell.operations[g]), bool(allowed),
                       reason))
  return out


def parse_generators(text: str, cell: P1Cell) -> List[int]:
  """Reversing elements as x,y,z strings separated by ';' (what the GUI stores)
  or as 1-based numbers into the list of independent elements -> operation indices."""
  text = str(text or "").strip()
  if not text:
    return []
  gens = generators(cell)
  if re.fullmatch(r"[\d\s,]+", text):
    found = []
    for t in re.split(r"[\s,]+", text):
      if t:
        i = int(t) - 1
        if not 0 <= i < len(gens):
          raise SpinError("Symmetry element %s does not exist; there are %d independent "
                          "elements (spy.XHARPyQE.symops() lists them)" % (t, len(gens)))
        found.append(gens[i])
    return sorted(set(found))
  labels = [_normalise_xyz(cell.operation_labels[g]) for g in gens]
  found = []
  for t in text.split(";"):
    t = _normalise_xyz(t)
    if not t:
      continue
    if t not in labels:
      raise SpinError("%s is not one of the independent symmetry elements of this structure "
                      "(%s); select them again" % (t, "; ".join(cell.operation_labels[g]
                                                              for g in gens)))
    found.append(gens[labels.index(t)])
  return sorted(set(found))


def _orbit_size(cell: P1Cell, representative: int) -> int:
  x0 = cell.atoms[representative].frac
  return cell.asu_count // max(1, sum(1 for op in cell.operations
                                       if _same_site(_apply(op, x0), x0)))


def _check_net(cell: P1Cell, moments: Dict[str, float], atom_moment: List[float], n: int,
               net_units: int, unpaired_electrons: float) -> None:
  """Refuse starting moments that clearly disagree with the net unpaired count.

  The moments are only a starting guess, so a moderate difference is fine (0.7 on
  one atom of a radical); a factor such as an atom on a special position counted
  as a whole one per asymmetric unit is not.
  """
  if not any(moments.values()):
    return
  implied = sum(atom_moment)
  if abs(implied - n) <= max(1.0, 0.5 * abs(implied)):
    return
  msg = ("The starting moments add up to %g unpaired electron(s) per unit cell, but %g "
         "per asymmetric unit sets %d (%d asymmetric units in the cell)."
         % (implied, unpaired_electrons, n, cell.asu_count))
  if net_units:
    msg += " Set the unpaired electrons per asymmetric unit to %g." % (implied / net_units)
    special = [l for l, rep in zip(cell.labels, cell.representatives)
               if moments.get(l) and _orbit_size(cell, rep) < cell.asu_count]
    if special:
      msg += (" %s on a special position count%s with %s share of the asymmetric unit, "
              "e.g. 2 for a high-spin Fe(II) on an inversion centre in P2(1)/c."
              % (", ".join(special), "s" if len(special) == 1 else "",
                 "its" if len(special) == 1 else "their"))
  else:
    msg += " This order cancels the moments; the net count is 0."
  raise SpinError(msg)


def setup(cell: P1Cell, unpaired_electrons: float, site_moments: str = "",
          flipping_operations: str = "") -> SpinSetup:
  moments = parse_site_moments(site_moments, cell.labels)
  reversing = parse_generators(flipping_operations, cell)
  if reversing and not any(moments.values()):
    raise SpinError("Reversing symmetry elements need site moments, e.g. 'Cu1 1'")
  flipped: List[int] = []
  if reversing:
    flipped = flips_from_generators(cell, reversing)
    if flipped is None:
      raise SpinError(
        "No consistent magnetic order reverses exactly %s; check the symmetry elements again"
        % "; ".join(cell.operation_labels[g] for g in reversing))
    check_magnetic_group(cell, flipped)
  down = len(flipped)               # one asymmetric unit per operation
  up = cell.asu_count - down
  total = unpaired_electrons * (up - down)
  n = int(round(total))
  if abs(total - n) > 1e-6:
    raise SpinError(
      "%g unpaired electron(s) per asymmetric unit give %g per unit cell (%d asymmetric "
      "units); the cell needs a whole number." % (unpaired_electrons, total, cell.asu_count))
  if abs(n) > cell.electrons:
    raise SpinError("%d unpaired electrons exceed the %d electrons of the unit cell."
                    % (abs(n), cell.electrons))
  polarised = bool(n) or any(moments.values())
  if (cell.electrons - n) % 2:
    if not polarised:
      raise SpinError(
        "The unit cell has an odd number of electrons (%d), so it cannot be closed-shell. "
        "Choose Unpaired electrons under Spin in the XHARPy-QE settings and set them per "
        "asymmetric unit, e.g. 1 for a radical." % cell.electrons)
    raise SpinError(
      "%d unpaired electrons per unit cell do not fit its %d electrons: both must be even "
      "or both odd." % (abs(n), cell.electrons))

  # starting moment of every cell atom: its asymmetric-unit atom's, reversed on flipped images
  atom_moment: List[float] = []
  for atom in cell.atoms:
    label = cell.labels[atom.asym_index]
    m = moments.get(label, 0.0)
    if m and flipped:
      x0 = cell.atoms[cell.representatives[atom.asym_index]].frac
      stabiliser = [k for k, op in enumerate(cell.operations) if _same_site(_apply(op, x0), x0)]
      if any(k in flipped for k in stabiliser):
        raise SpinError(
          "%s sits on a special position that a reversing operation maps onto itself, so "
          "its moment must vanish in this order; set it to 0 or reverse other symmetry "
          "elements." % label)
      if atom.op_index in flipped:
        m = -m
    atom_moment.append(m)
  _check_net(cell, moments, atom_moment, n, up - down, unpaired_electrons)

  species: List[Species] = []
  atom_species: List[int] = []
  for atom, m in zip(cell.atoms, atom_moment):
    key = next((i for i, s in enumerate(species) if s.element == atom.element and s.moment == m),
               None)
    if key is None:
      split = [s for s in species if s.element == atom.element and s.moment]
      name = atom.element if not m else "%s%d" % (atom.element, len(split) + 1)
      if len(name) > 3:
        raise SpinError("Too many different starting moments on %s (QE species labels "
                        "have at most 3 characters)" % atom.element)
      species.append(Species(name, atom.element, m))
      key = len(species) - 1
    atom_species.append(key)

  if not polarised:
    description = "closed shell"
  else:
    description = "collinear spin-polarised, net %d unpaired electron(s) per unit cell" % n
    if moments:
      description += "; starting moments " + ", ".join(
        "%s %+g" % (l, m) for l, m in moments.items())
    if flipped:
      description += "; reversed by " + "; ".join(cell.operation_labels[k] for k in reversing)
  return SpinSetup(polarised, n, tuple(species), tuple(atom_species), description)
