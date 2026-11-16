"""Install the XHARPyQE Olex2 plugin.

Inside Olex2, paste into the command line:

  @py "import urllib.request as u;exec(u.urlopen('https://raw.githubusercontent.com/Niolon/xhqe-plugin/main/install.py').read(),dict())"

This downloads the plugin from GitHub, registers it in plugins.xld, fetches
the XHARPy-QE executables and asks for a restart.

From an unzipped xhqe-plugin folder, inside Olex2 (forward slashes):

  @py "import runpy;runpy.run_path('C:/Users/me/Downloads/xhqe-plugin/install.py')"

This installs the plugin from that folder, and the XHARPy-QE executables from
a release zip or unpacked release placed next to install.py, if there is one.

From a checkout, for development or offline installs:

  python install.py --olex2 D:/olex2 [--package xharpy-qe-...-windows-x86_64.zip | <unpacked folder>]

The executables then go to the Olex2 data folder on first use
(spy.XHARPyQE.install()), or are installed now when --package is given.
"""
import io
import os
import re
import shutil
import sys
import tempfile
import time
import urllib.request
import zipfile

REPO = "Niolon/xhqe-plugin"
REF = "main"
PLUGIN = "XHARPyQE"
FOLDER = "plugin-" + PLUGIN


def plugin_lib(olex2_dir):
  return os.path.join(olex2_dir, "util", "pyUtil", "PluginLib")


def copy_plugin(src, olex2_dir):
  """Replace the plugin folder with `src`; user settings live elsewhere and survive.

  Copies into a staging folder and renames it into place. On Windows a virus
  scanner or indexer may briefly hold freshly copied files and refuse the
  rename; after a few retries the files are copied over the old folder instead.
  """
  if not os.path.isdir(src):
    raise RuntimeError("No %s folder in %s" % (FOLDER, os.path.dirname(src)))
  target = os.path.join(plugin_lib(olex2_dir), FOLDER)
  staging = target + ".new"
  ignore = shutil.ignore_patterns("__pycache__", "*.pyc")
  shutil.rmtree(staging, ignore_errors=True)
  shutil.copytree(src, staging, ignore=ignore)
  for attempt in range(5):
    shutil.rmtree(target, ignore_errors=True)
    try:
      os.replace(staging, target)
      return target
    except OSError:
      time.sleep(0.5 * (attempt + 1))
  shutil.copytree(staging, target, ignore=ignore, dirs_exist_ok=True)
  shutil.rmtree(staging, ignore_errors=True)
  return target


def register(olex2_dir):
  """Add the plugin to plugins.xld, which Olex2 reads at start-up."""
  path = os.path.join(olex2_dir, "plugins.xld")
  if not os.path.exists(path):
    text = "<Plugin\n>\n"
  else:
    with open(path) as f:
      text = f.read()
  if re.search(r"<\s*%s\s*>" % PLUGIN, text):
    return
  if not re.search(r"<\s*Plugin\b", text):
    text = "<Plugin\n>\n" + text
  text = re.sub(r"(<\s*Plugin\b[^\n]*\n?)", lambda m: m.group(1).rstrip("\n") + "\n<%s>\n" % PLUGIN,
                text, count=1)
  with open(path, "w") as f:
    f.write(text)


def install_package(target, data_dir, package=None):
  """Install the XHARPy-QE executables with the plugin's own installer."""
  sys.path.insert(0, target)
  try:
    for name in [m for m in sys.modules if m == "xhqe" or m.startswith("xhqe.")]:
      del sys.modules[name]
    from xhqe import binaries
  finally:
    sys.path.remove(target)
  root = os.path.join(data_dir, PLUGIN, "xharpy-qe")
  if package is None:
    if binaries.find_toolchain(root):
      return binaries.find_toolchain(root)
    return binaries.install_latest("Niolon/xharpy-qe", root)
  if os.path.isdir(package):
    found = binaries.toolchain_at(package)
    if found is None:
      raise RuntimeError("No XHARPy-QE package in " + package)
    dst = os.path.join(root, found.name)
    shutil.rmtree(dst, ignore_errors=True)
    shutil.copytree(found.root, dst)
    return binaries.activate(root, dst)
  return binaries.unpack(package, root)


def local_package(folder):
  """An XHARPy-QE release zip or unpacked release shipped next to install.py, if any."""
  candidates = sorted(os.listdir(folder))
  for name in candidates:  # unpacked releases first: they need no extraction
    path = os.path.join(folder, name)
    if os.path.isdir(os.path.join(path, "bin")) and (name.startswith("xharpy-qe") or name == "xharpy-qe-files"):
      return path
  for name in candidates:
    if name.startswith("xharpy-qe-") and name.endswith((".zip", ".tar.gz", ".tar.xz")):
      return os.path.join(folder, name)
  return None


def install_in_olex2(repo=REPO, ref=REF, local=None):
  """Install into the running Olex2: from GitHub, or from the unzipped folder `local`."""
  from olexFunctions import OV
  olex2_dir = OV.BaseDir()
  package = None
  if local:
    print("Installing XHARPyQE from %s ..." % local)
    target = copy_plugin(os.path.join(local, FOLDER), olex2_dir)
    package = local_package(local)
  else:
    url = "https://github.com/%s/archive/%s.zip" % (repo, ref)
    print("Downloading %s ..." % url)
    request = urllib.request.Request(url, headers={"User-Agent": "XHARPyQE-installer"})
    with urllib.request.urlopen(request, timeout=60) as r:
      archive = zipfile.ZipFile(io.BytesIO(r.read()))
    scratch = tempfile.mkdtemp(prefix="xhqe-")
    try:
      archive.extractall(scratch)
      top = [d for d in os.listdir(scratch) if os.path.isdir(os.path.join(scratch, d))][0]
      target = copy_plugin(os.path.join(scratch, top, FOLDER), olex2_dir)
    finally:
      shutil.rmtree(scratch, ignore_errors=True)
  register(olex2_dir)
  print("Plugin installed in " + target)
  try:
    if package:
      print("Installing the XHARPy-QE executables from %s ..." % package)
    found = install_package(target, OV.DataDir(), package)
    print("XHARPy-QE executables: " + found.root)
  except Exception as e:
    print("The XHARPy-QE executables were not installed (%s).\n"
          "After the restart run spy.XHARPyQE.install(path of the release zip or folder)." % e)
  print("Restart Olex2 to load XHARPyQE.")


def main(argv):
  import argparse
  p = argparse.ArgumentParser(description="Install the XHARPyQE plugin from this checkout.")
  p.add_argument("--olex2", required=True, help="Olex2 installation folder")
  p.add_argument("--package", help="XHARPy-QE release zip or unpacked package folder")
  p.add_argument("--data-dir", help="Olex2 user data folder (needed with --package)")
  args = p.parse_args(argv)
  here = os.path.dirname(os.path.abspath(__file__))
  target = copy_plugin(os.path.join(here, FOLDER), args.olex2)
  register(args.olex2)
  print("Plugin installed in " + target)
  if args.package:
    if not args.data_dir:
      p.error("--package needs --data-dir (shown by spy.XHARPyQE.status() in Olex2)")
    print("XHARPy-QE executables: " + install_package(target, args.data_dir, args.package).root)


try:
  import olx  # noqa: F401  present only inside Olex2
except ImportError:
  if __name__ == "__main__":
    main(sys.argv[1:])
else:
  # Run with runpy.run_path from an unzipped folder: __file__ is set and the
  # plugin folder sits next to this file. exec'd from the GitHub URL: neither.
  _here = os.path.dirname(os.path.abspath(globals().get("__file__", "")))
  _local = _here if globals().get("__file__") and os.path.isdir(os.path.join(_here, FOLDER)) else None
  install_in_olex2(local=_local)
