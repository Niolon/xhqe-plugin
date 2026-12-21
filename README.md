# XHARPyQE for Olex2

An Olex2 plugin that offers [XHARPy-QE](https://github.com/Niolon/xharpyqe)
as a form-factor source in NoSpherA2. XHARPy-QE partitions a periodic Quantum
ESPRESSO density (Hirshfeld, MBIS, EMBIS, fixed-core EMBIS) and writes the
`.tscb` table that NoSpherA2's HAR loop refines against.

## Install

Paste into the Olex2 command line and restart Olex2:

```
@py "import urllib.request as u;exec(u.urlopen('https://raw.githubusercontent.com/Niolon/xhqe-plugin/main/install.py').read(),dict())"
```

This copies the plugin into `util/pyUtil/PluginLib/plugin-XHARPyQE`, registers
it in `plugins.xld` and downloads the XHARPy-QE executables for your platform
(Windows or Linux, x86-64) from the latest GitHub release, checked against its
`SHA256SUMS`, into the Olex2 user data folder.

Without network access to the release, install the executables after the
restart from a downloaded package or an unpacked one:

```
spy.XHARPyQE.install(C:/Downloads/xharpy-qe-0.1.0-91e7793-windows-x86_64.zip)
spy.XHARPyQE.install(D:/xharpy-qe-0.1.0-91e7793-windows-x86_64)
```

### From an unzipped folder (test versions)

No Python installation is needed; everything runs inside Olex2.

1. Unzip `xhqe-plugin.zip`, for example to `C:\Users\<you>\Downloads\xhqe-plugin`.
   The folder contains `install.py`, `plugin-XHARPyQE` and, if supplied, the
   XHARPy-QE executables as a release zip
   (`xharpy-qe-0.1.0-...-windows-x86_64.zip`) or an unpacked release folder.
   Leave the release zip zipped.
2. Start Olex2 and paste into its command line, with the path to *your*
   `install.py` and forward slashes:

   ```
   @py "import runpy;runpy.run_path('C:/Users/<you>/Downloads/xhqe-plugin/install.py')"
   ```

   The console reports where the plugin and the executables were installed.
3. Restart Olex2. The console shows `Loading XHARPyQE 0.1.0`.
4. In *Work → Refine → NoSpherA2*, choose **XHARPy-QE** as *Source of .tsc*.

If no executables were in the folder, install them after the restart with
`spy.XHARPyQE.install(path of the release zip or folder)`. To update, unzip
the new version and run the same command again. If Olex2 is installed in a
protected folder such as `C:\Program Files`, start Olex2 with
*Run as administrator* for the installation.

To uninstall, delete `util\pyUtil\PluginLib\plugin-XHARPyQE` in the Olex2
folder and remove the line `<XHARPyQE>` from `plugins.xld` there.

### From a checkout (development)

```
python install.py --olex2 D:\olex2 [--package <zip or folder> --data-dir <Olex2 DataDir>]
```

## Use

1. In *Refine → NoSpherA2*, choose **XHARPy-QE** as the source. If the
   executables are missing, the entry reads **Get XHARPy-QE** and installs them.
2. Pick the functional, partition and accuracy in the block below the
   drop-down, then refine as with any other NoSpherA2 source. Tick
   **Iterative** (NoSpherA2's own setting, with **Max Cycles**) to cycle table
   and refinement until convergence. Each cycle restarts QE and the partition
   from the previous one automatically as long as the model only moved a
   little (same atoms and element types, same cell, no atom moved by more than
   0.3 Å); otherwise it starts from scratch and the console says why.

Like NoSpherA2's own sources, a calculation first moves the previous run's
files (table, `.wfnlog`, wavefunction) into `olex2/NoSpherA2_history`, and puts
them back if it fails. The table records its settings in its header
(`NSA2_source`, `NSA2_origin`, the model fingerprint and `NSA2_XHARPY.*`), so
NoSpherA2's runs history, the calculation log and the CIF still know how a table
was made after it has been archived and switched back.

`spy.XHARPyQE.tsc()` computes a table once without refining;
`spy.XHARPyQE.status()` shows the installation and the current settings;
`spy.XHARPyQE.symops()` lists the independent symmetry elements of the structure
and whether each can reverse the spins.

### Settings (`snum.xharpyqe`)

| Setting | Default | |
| --- | --- | --- |
| `functional` | `r2scan` | best first in the functional campaign: `r2scan` (R2SCAN, NC only), `thfco` (TH-FCO), `thfc`, `th4`, `hcth407`, `rpbe`, `pbemol`, `olyp`, `pbe` |
| `family` | `nc` | atomic datasets: `nc` (Norm-conserving pseudopotentials, ONCV with SPMS recipes) or `uspp` (Ultrasoft pseudopotentials, PSLibrary), both with matched all-electron reconstruction, or `paw` (PAW datasets, PSLibrary) |
| `partition` | `hirshfeld` | `hirshfeld`, `embis_fixed_core`, `mbis`, `embis` (PAW only), `dsds` (fit weighted with the model's U_iso/U_eq) |
| `accuracy_mode` | `work` | use `publish` for the final cycles |
| `recommended_cutoffs` | on | largest cutoffs suggested by the atomic datasets (NC: 1e-4 Ha/electron from the ONCV convergence tables, ecutrho = 4 x ecutwfc); ecutrho is raised further if the data resolution needs it |
| `ecutwfc`, `ecutrho` | 40, 200 Ry | used when `recommended_cutoffs` is off |
| `kpoints` | `gamma` | or a grid such as `2 2 1` |
| `spin_mode` | `closed` | `closed`; `unpaired`: collinear spin-polarised with the same moment in every asymmetric unit; `sites`: starting moments per atom, optionally reversed by symmetry elements |
| `unpaired_electrons` | 0 | per asymmetric unit, `unpaired` mode only; the cell moment is this times the asymmetric units in the cell (`0.5` for a radical on a twofold special position). In `sites` mode the cell moment is the sum of the starting moments over the cell |
| `site_moments` | blank | `sites`: signed starting moments on asymmetric-unit atoms, e.g. `Cu1 1 Cu2 -1`; such atoms become separate QE species. Set in the table of the settings block |
| `spin_flip_ops` | blank | `sites`: the independent symmetry elements (generators) that reverse the moments, as `x,y,z` strings; the reversal of all other operations follows (k = 0 magnetic order). Ticked in the table, where elements that no consistent order can reverse, or that fix a moment-carrying atom on a special position, are greyed out |
| `threads` | `auto` | OpenMP threads; `auto` uses every core |

Atomic datasets (pseudopotentials or PAW datasets) are generated with PBE on
first use (`xharpy-oncvpsp.x` for
NC, `xharpy-pslibrary.x` for USPP and PAW; seconds to about 20 s per element)
and cached in the Olex2 data folder. Other functionals are applied through
QE's `input_dft` (Libxc); the plugin checks that QE resolved the requested
functional. R2SCAN is a meta-GGA and therefore NC only.

### Limitations

- Ordered structures only: no `PART` disorder or partial occupancy.
- The unit cell is neutral: a net charge from ionic scattering types, or a
  non-zero NoSpherA2 Charge, is refused. Ionic types that balance are fine;
  the atomic datasets are neutral either way.
- Spin is collinear and the total density is partitioned; no spin-resolved
  form factors. Magnetic orders need a k = 0 magnetic space group: magnetic
  cells larger than the unit cell are not covered. Site moments lower the
  symmetry QE uses, so those runs are slower.
- One `.tscb` per structure; `.tsc`/`.tscb` files from elsewhere are still
  selected through NoSpherA2's own list.

## Layout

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
tests/                  python -m unittest discover -s tests
```

Only `olex_model`, `service`, `nosphera2`, `gui` and `commands` import Olex2;
everything else is plain Python 3.8 and covered by the tests.

## Citing

After every table calculation the plugin writes
`<structure>_XHARPy-QE_citations.txt` next to the structure and names it in the
Olex2 log. It holds a methods paragraph for the settings that were used,
cited by BibTeX key (e.g. `[Ruth2022]`), the plain-text references labelled
with the same keys and with DOIs, and the BibTeX entries for reference
managers. The CIF entry `_olex2_refine_details` lists the same
references. All bibliographic data were checked against Crossref.

Always cite:

- P. N. Ruth, R. Herbst-Irmer and D. Stalke, *IUCrJ* **9**, 286 (2022),
  doi:10.1107/S2052252522001385 (HAR with periodic plane-wave densities)
- F. Kleemiss *et al.*, *Chem. Sci.* **12**, 1675 (2021),
  doi:10.1039/D0SC05526C (NoSpherA2)
- P. Giannozzi *et al.*, *J. Phys.: Condens. Matter* **21**, 395502 (2009) and
  **29**, 465901 (2017) (Quantum ESPRESSO)

plus the partitioning method, the functional and the atomic datasets as listed
in the CIF.

## License

GPL-3.0-or-later, like XHARPy-QE.
