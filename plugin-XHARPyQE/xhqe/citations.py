"""References for a calculation, as plain text and BibTeX.

keys_for() decides which works a set of options must cite; the CIF entry and
the citations file both use it. The bibliographic data come from Crossref
(citation_data.py).
"""
from __future__ import annotations

import re
import unicodedata
from typing import Iterable, List, Sequence

from . import functionals
from .citation_data import DATA

PARTITION = {
  "hirshfeld": ("hirshfeld",),
  "mbis": ("mbis",),
  "embis": ("embis",),
  "embis_fixed_core": ("embis",),
  "dsds": (),          # no separate publication yet; covered by the XHARPy-QE citation
}
DATASETS = {
  "nc": ("oncvpsp", "spms"),
  "uspp": ("pslibrary",),
  "paw": ("pslibrary",),
}
ET_AL = 5   # plain text lists up to this many authors, otherwise "first et al."


def keys_for(functional: str, family: str, partition: str, olex2: bool = False) -> List[str]:
  """The works to cite for these options, in the order they are introduced."""
  f = functionals.get(functional)
  keys = ["xharpy", "nospherA2"] + (["olex2"] if olex2 else []) + ["qe2009", "qe2017"]
  keys += list(f.references)
  if f.input_dft:
    keys.append("libxc")
  keys += list(DATASETS[family]) + list(PARTITION[partition])
  return list(dict.fromkeys(keys))


def to_ascii(text: str) -> str:
  text = text.replace("–", "-").replace("—", "-")
  text = unicodedata.normalize("NFKD", text)
  return "".join(c for c in text if not unicodedata.combining(c)).encode("ascii", "replace").decode()


def _initials(given: str) -> str:
  parts = []
  for word in given.replace(".", " ").split():
    parts.append("-".join(p[0] + "." for p in word.split("-") if p))
  return " ".join(parts)


def _author(given: str, family: str) -> str:
  return ("%s %s" % (_initials(given), family)).strip()


def _join(names: Sequence[str]) -> str:
  if len(names) == 1:
    return names[0]
  return ", ".join(names[:-1]) + " and " + names[-1]


def plain(key: str) -> str:
  """'F. L. Hirshfeld, Theor. Chim. Acta 44, 129-138 (1977). doi:10.1007/BF00549096'"""
  d = DATA[key]
  names = [_author(g, f) for g, f in d["authors"]]
  authors = names[0] + " et al." if len(names) > ET_AL else _join(names)
  return "%s, %s %s, %s (%d). doi:%s" % (authors, d["abbrev"], d["volume"], d["pages"],
                                         d["year"], d["doi"])


def bibtex_key(key: str) -> str:
  d = DATA[key]
  family = to_ascii(d["authors"][0][1]) if d["authors"] else key
  return re.sub(r"[^A-Za-z]", "", family) + str(d["year"])


def bibtex(key: str) -> str:
  d = DATA[key]
  authors = " and ".join("%s, %s" % (f, g) if g else f for g, f in d["authors"])
  fields = [
    ("author", authors),
    ("title", "{%s}" % d["title"]),
    ("journal", d["journal"]),
    ("volume", d["volume"]),
    ("pages", d["pages"].replace("–", "--")),
    ("year", str(d["year"])),
    ("doi", d["doi"]),
  ]
  body = ",\n".join("  %s = {%s}" % (name, value) for name, value in fields)
  return "@article{%s,\n%s\n}" % (bibtex_key(key), body)


def cite(*keys: str) -> str:
  """In-text citation by BibTeX key, e.g. '[Giannozzi2009, Giannozzi2017]'."""
  return "[%s]" % ", ".join(bibtex_key(k) for k in keys)


def keyed(keys: Iterable[str]) -> str:
  """Plain-text reference list labelled with the BibTeX keys used by cite()."""
  return "\n".join("[%s] %s" % (bibtex_key(k), plain(k)) for k in keys)
