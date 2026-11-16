"""Olex2 entry point: imported at start-up because plugins.xld lists XHARPyQE.

Only wiring happens here: parameters, commands and the NoSpherA2 bridge.
"""
import os

import olx

PLUGIN_DIR = os.path.dirname(os.path.abspath(__file__))


def _adopt_phil():
  with open(os.path.join(PLUGIN_DIR, "xharpyqe.phil"), encoding="utf-8") as f:
    olx.phil_handler.adopt_phil(phil_string=f.read())
  olx.phil_handler.rebuild_index()


def _load():
  from xhqe import __version__, commands, nosphera2
  from xhqe.service import Service

  _adopt_phil()
  service = Service()
  commands.register(service)
  nosphera2.attach(service)
  print("Loading XHARPyQE %s" % __version__)


try:
  _load()
except Exception as e:
  print("XHARPyQE failed to load: %s" % e)
