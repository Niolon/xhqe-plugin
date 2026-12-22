"""XHARPy-QE integration for Olex2.

Layers, from the bottom up:

  crystal, spin, qe_input, settings, process  pure Python, no Olex2 imports
  binaries, pseudo, calculation         filesystem and subprocess work, no Olex2 imports
  olex_model                            reads the current structure through Olex2/cctbx
  service                               the plugin's use cases, wired to Olex2 parameters
  nosphera2, gui                        the only modules that touch NoSpherA2 internals
  commands                              spy.XHARPyQE.* registrations

Only the last four may import olex, olx or olexFunctions.
"""

__version__ = "0.3.0"
