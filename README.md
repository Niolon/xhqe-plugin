# XHARPyQE for Olex2

An Olex2 plugin that adds [XHARPy-QE](https://github.com/Niolon/xharpyqe) as a
source of aspherical form factors for Hirshfeld atom refinement (HAR) in
NoSpherA2. XHARPy-QE computes the periodic electron density of the crystal
with Quantum ESPRESSO, partitions it into atomic contributions (Hirshfeld,
MBIS, EMBIS, fixed-core EMBIS or DSDS) and writes the `.tscb` table that
NoSpherA2 refines against. Molecular crystals, salts, network solids and
open-shell or magnetic structures are all handled in the same periodic
model.

## Requirements

- Olex2 with NoSpherA2.
- Windows or Linux on x86-64. The XHARPy-QE executables are downloaded from
  the public [release page](https://github.com/Niolon/xharpyqe/releases);
  no Python installation, compiler or Quantum ESPRESSO installation is
  needed.
- Several CPU cores help: the calculation uses all but one by default.
- A local folder for the structure: the calculation writes large temporary
  files to `olex2/XHARPyQE` next to it, which Dropbox, OneDrive and other
  synchronised folders handle badly.

## Installation

Paste into the Olex2 command line and restart Olex2:

```
@py "import urllib.request as u;exec(u.urlopen('https://raw.githubusercontent.com/Niolon/xhqe-plugin/main/install.py').read(),dict())"
```

This installs the plugin into `util/pyUtil/PluginLib/plugin-XHARPyQE`,
registers it in `plugins.xld` and downloads the XHARPy-QE executables for
your platform from the latest release, checked against the release's
`SHA256SUMS`, into the Olex2 user data folder. After the restart, the
console shows `Loading XHARPyQE` and **XHARPy-QE** appears as a *Source of
.tsc* in *Work → Refine → NoSpherA2*.

If Olex2 is installed in a protected folder such as `C:\Program Files`,
start it with *Run as administrator* for the installation.

**Updating.** Run the same command again to update the plugin.
`spy.XHARPyQE.install()` replaces the executables with the latest release;
`spy.XHARPyQE.status()` shows the installed versions.

**Uninstalling.** Delete `util\pyUtil\PluginLib\plugin-XHARPyQE` in the
Olex2 folder and remove the line `<XHARPyQE>` from `plugins.xld` there.

For computers without internet access, see
[Offline and development installation](#offline-and-development-installation).

## Use

1. In *Refine → NoSpherA2*, choose **XHARPy-QE** as the source. If the
   executables are missing, the entry reads **Get XHARPy-QE** and installs
   them.
2. Choose the functional, the partition and the accuracy in the block below
   the drop-down, then refine as with any other NoSpherA2 source. Tick
   **Iterative** (NoSpherA2's own setting, with **Max Cycles**) to cycle
   table and refinement until convergence. Use the `publish` accuracy for
   the final cycles. NoSpherA2's **Test**, **Work** and **Final** buttons
   set the accuracy to `test`, `work` and `publish`.
3. The **Charge** field of the NoSpherA2 Properties must be 0: the unit cell
   is neutral. **Multiplicity** (2S + 1, for one molecule) may stay at 1;
   if it is larger, it must agree with the **Spin** setting below (Unpaired
   electrons = Multiplicity − 1, which is also the default), otherwise the
   calculation stops with an explanation. Site moments ignore it.

Each cycle restarts Quantum ESPRESSO and the partition from the previous one
as long as the model only moved a little (same atoms and element types, same
cell, no atom moved by more than 0.3 Å, unchanged spin settings); otherwise it
starts from scratch and the console says why.

Like NoSpherA2's own sources, a calculation first moves the previous run's
files (table, `.wfnlog`, wavefunction) into `olex2/NoSpherA2_history` and
puts them back if it fails. The table records its settings in its header
(`NSA2_source`, `NSA2_origin`, the model fingerprint and `NSA2_XHARPY.*`), so
NoSpherA2's run history, the calculation log and the CIF still know how a
table was made after it has been archived and restored.

Commands:

| Command | |
| --- | --- |
| `spy.XHARPyQE.tsc()` | compute a table once, without refining |
| `spy.XHARPyQE.status()` | installation and current settings |
| `spy.XHARPyQE.symops()` | the independent symmetry elements of the structure and whether each can reverse the spins |
| `spy.XHARPyQE.install([zip or folder])` | install the executables: the latest release, or a downloaded package |

### Open-shell and magnetic structures

The **Spin** setting selects a closed-shell calculation (default) or a
collinear spin-polarised one:

- **unpaired**: the same number of unpaired electrons in every asymmetric
  unit, for radicals and ferromagnetically aligned centres. Use `0.5` for a
  radical on a twofold special position.
- **sites**: unpaired electrons per atom, set in a table of the
  asymmetric-unit atoms, with a checkbox for each independent symmetry
  element that reverses the moments. This covers antiferromagnetic and
  ferrimagnetic orders with k = 0. The cell moment is the sum of the moments
  over the unit cell. Elements that no consistent order can reverse, or that
  would reverse a moment on an atom sitting on them, are greyed out.

Each element's info box suggests typical moments for its common oxidation
and spin states. After editing the model, **Update list** reads the atoms
and symmetry again; moments of deleted or renamed atoms are removed. The
moments are only the starting guess: the converged spin density follows
from the calculation, and is carried over to the next cycle.

### Settings (`snum.xharpyqe`)

| Setting | Default | |
| --- | --- | --- |
| `functional` | `r2scan` | best first: `r2scan` (R2SCAN, NC only), `thfco` (TH-FCO), `thfc`, `th4`, `hcth407`, `rpbe`, `pbemol`, `olyp`, `pbe` |
| `family` | `nc` | atomic datasets: `nc` (norm-conserving ONCV pseudopotentials, SPMS recipes) or `uspp` (ultrasoft pseudopotentials, PSLibrary), both with matched all-electron reconstruction, or `paw` (PAW datasets, PSLibrary) |
| `dataset_quality` | `recommended` | *Explicit electrons* for `uspp` and `paw`: `recommended` (Standard), `high` (More) or `low` (Fewer); see [Atomic datasets](#atomic-datasets) |
| `partition` | `hirshfeld` | `hirshfeld`, `embis_fixed_core`, `mbis`, `embis` (PAW only), `dsds` (fit weighted with the model's U_iso/U_eq) |
| `accuracy_mode` | `work` | `publish` for the final cycles |
| `recommended_cutoffs` | on | largest cutoffs suggested by the atomic datasets (NC: 1e-4 Ha/electron from the ONCV convergence tables, ecutrho = 4 × ecutwfc); ecutrho is raised further if the resolution of the data needs it |
| `ecutwfc`, `ecutrho` | 40, 200 Ry | used when `recommended_cutoffs` is off |
| `kpoints` | `gamma` | or a Monkhorst-Pack grid such as `2 2 1` |
| `conv_thr_per_atom` | 1e-7 Ry | SCF convergence threshold per atom in the unit cell |
| `mixing_beta` | 0.4 | SCF density mixing factor |
| `spin_mode` | `closed` | `closed`, `unpaired` or `sites` (see above) |
| `unpaired_electrons` | 0 | `unpaired` mode: unpaired electrons per asymmetric unit |
| `site_moments` | blank | `sites` mode: signed unpaired electrons per atom in Bohr magnetons, e.g. `Cu1 1 Cu2 -1`; set in the table |
| `spin_flip_ops` | blank | `sites` mode: the symmetry elements that reverse the moments, as `x,y,z` strings; set in the table |
| `threads` | `auto` | OpenMP threads; `auto` uses every core but one |
| `diagnostics` | off | detailed diagnostics and timings in the XHARPy-QE log |
| `d_min_margin` | 0.02 | fraction by which the table extends beyond the resolution of the data |

User-level settings (`user.xharpyqe`): `package_dir` (an unpacked release to
use instead of the installed one), `pseudo_dir` (folder for the atomic
datasets; default the Olex2 data folder) and `release_repo`.

### Atomic datasets

Atomic datasets (pseudopotentials or PAW datasets) are generated with PBE on
first use, by `xharpy-oncvpsp.x` for NC and `xharpy-pslibrary.x` for USPP
and PAW, in seconds to about 20 s per element, and cached in the Olex2 data
folder. Other functionals are applied through Quantum ESPRESSO's
`input_dft` (Libxc); the plugin checks that the requested functional was
used. R2SCAN is a meta-GGA and is therefore available with NC datasets
only.

| Family | Elements |
| --- | --- |
| NC (SPMS) | H–La, Hf–Bi |
| USPP, PAW (PSLibrary) | H–Am |

**Explicit electrons (USPP and PAW).** The innermost electrons of each atom
are held fixed, as in the free atom; only the outer electrons are calculated
in the crystal. *Explicit electrons*, next to *Use recommended*, decides how
many of the inner electrons are calculated as well:

- **Standard** (default): a well-tested choice for every element.
- **More (slower)**: also calculates the next inner shell. Use it with
  high-resolution data of heavier atoms, and for the elements where Standard
  holds that shell fixed:

  | Elements | Also calculated with More |
  | --- | --- |
  | Fe, Ni, Cu, Zn / Pd, Ag, Cd / Hg | 3s3p / 4s4p / 5s5p |
  | Ir, Pt | 5s5p and 4f |
  | Hf, Ta, W, Re, Os, Au | 4f |
  | Ce–Lu | 4f (needed for a moment on the 4f electrons) |
  | Ge, As, Se, Br / Sb, Te, I | 3d / 4d |

  For all other elements, More calculates the same electrons as Standard.
  More raises the cutoffs and the run time: Fe has 16 instead of 8
  calculated electrons and needs 71 instead of 46 Ry. The info button of the
  *Cutoffs/Basis* row names the elements of the current structure that More
  changes, and each element's info box in the site-moment table says what
  More adds for it.
- **Fewer (faster)**: for quick tests only.

In PSLibrary terms the three choices are its `recommended`, `high` and `low`
recipe tiers (`dataset_quality` in the settings). An element without a recipe
in the chosen tier uses the recommended one; where a tier holds several, the
one with the most (high) or fewest (low) semicore shells is taken. Each
choice is generated once and cached. The recipes used are printed in the
console and recorded in the table header, the CIF and the citations file.
Norm-conserving SPMS has one recipe per element, so the setting is hidden
for it.

With Standard, the lanthanides keep the 4f shell in the core, so a moment
on a lanthanide only polarises 5d/6s; choose More for a 4f moment. The actinides U–Am have 5f in the valence in every tier.

### Limitations

- Ordered structures only: no `PART` disorder or partial occupancy.
- No modulated structures: a structure with a modulation vector q is refused,
  since XHARPy-QE writes no satellite table (`.tscm`).
- The unit cell must be neutral: a net charge from ionic scattering types,
  or a non-zero NoSpherA2 charge, is refused. Ionic types that balance are
  fine; the atomic datasets are neutral either way.
- Spin is collinear and the total density is partitioned; there are no
  spin-resolved form factors. Magnetic orders need k = 0: magnetic cells
  larger than the unit cell are not covered. Site moments lower the
  symmetry Quantum ESPRESSO can use, so those runs are slower.
- One `.tscb` per structure; `.tsc`/`.tscb` files from elsewhere are still
  selected through NoSpherA2's own list.

## Citing

After every table calculation the plugin writes
`<structure>_XHARPy-QE_citations.txt` next to the structure and names it in
the Olex2 log. It holds a methods paragraph for the settings used, cited by
BibTeX key (e.g. `[Ruth2022]`), the references with DOIs under the same
keys, and the BibTeX entries for reference managers. The CIF entry
`_olex2_refine_details` lists the same references.

Always cite:

- P. N. Ruth, R. Herbst-Irmer and D. Stalke, *IUCrJ* **9**, 286 (2022),
  doi:10.1107/S2052252522001385 (HAR with periodic plane-wave densities)
- F. Kleemiss *et al.*, *Chem. Sci.* **12**, 1675 (2021),
  doi:10.1039/D0SC05526C (NoSpherA2)
- P. Giannozzi *et al.*, *J. Phys.: Condens. Matter* **21**, 395502 (2009) and
  **29**, 465901 (2017) (Quantum ESPRESSO)

plus the partitioning method, the functional and the atomic datasets, as
listed in the citations file and the CIF.

## Offline and development installation

**Executables from a downloaded package.** Download the release package for
your platform (`xharpy-qe-<version>-windows-x86_64.zip` or
`...-linux-x86_64.tar.gz`) on another computer, then, in Olex2 with the
plugin installed:

```
spy.XHARPyQE.install(C:/Downloads/xharpy-qe-<version>-windows-x86_64.zip)
```

An unpacked package folder works as well.

**Plugin from a folder.** Unzip `xhqe-plugin.zip` (it contains
`install.py`, `plugin-XHARPyQE` and optionally a release package) and run
its installer from the Olex2 command line, with forward slashes:

```
@py "import runpy;runpy.run_path('C:/Users/<you>/Downloads/xhqe-plugin/install.py')"
```

A release package in the same folder is installed with it.

**From a checkout**, outside Olex2:

```
python install.py --olex2 D:\olex2 [--package <zip or folder> --data-dir <Olex2 DataDir>]
```

Run the tests with `python -m unittest discover -s tests`.

### Code layout

```
install.py              bootstrap (Olex2 one-liner) and local installer
plugin-XHARPyQE/
  XHARPyQE.py           Olex2 entry point: wiring only
  xharpyqe.phil         parameters
  xhqe/
    crystal.py          P1 cell record handed to the writers
    settings.py         calculation settings and validation
    functionals.py      functional catalogue (Libxc IDs)
    qe_input.py         pw.in / xharpy.in / hkl writers
    spin.py             spin state: aligned moments, site moments, magnetic order
    process.py          subprocess runner with log streaming
    binaries.py         release download, verification, unpacking
    pseudo.py           atomic dataset cache, suggested cutoffs
    calculation.py      one table computation, restarts between cycles
    olex_model.py       structure -> P1 cell via cctbx (Olex2 only)
    service.py          use cases bound to Olex2 parameters
    nosphera2.py        the NoSpherA2 bridge (wraps five entry points; archives
                        the previous run, writes the table header)
    gui.py              settings block shown inside NoSpherA2
    commands.py         spy.XHARPyQE.* commands
tests/                  unit tests
```

Only `olex_model`, `service`, `nosphera2`, `gui` and `commands` import
Olex2; everything else is plain Python 3.8 and covered by the tests.

## License

The plugin is released under the BSD 3-Clause License (see `LICENSE`), the
licence of the Olex2 GUI, so that it can become part of Olex2.

The XHARPy-QE executables it downloads (XHARPy-QE, Quantum ESPRESSO and the
dataset generators) are separate programs under GPL-3.0-or-later and other
open-source licences. The plugin runs them as separate processes and contains
none of their code; each release package carries its licence texts in
`licenses/`, and the source code is linked from the
[release page](https://github.com/Niolon/xharpyqe/releases).

The licence text is also inside `plugin-XHARPyQE`, so it travels with every
installed copy of the plugin.
