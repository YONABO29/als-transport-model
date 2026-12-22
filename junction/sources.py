"""Fetch fixed public source versions and read only their published numeric tables."""

import hashlib
import json
import re
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile

CATALOG = json.loads(Path(__file__).with_suffix(".json").read_text(encoding="utf8"))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check(path, entry):
    require(path.stat().st_size == entry["bytes"], f"Unexpected size of {path}")
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    require(digest == entry["sha256"], f"Unexpected SHA-256 for {path}")
    return path


def source(folder, key, download=False, catalog=CATALOG):
    """Keep an existing input intact even if its checksum is wrong."""
    entry = catalog[key]
    path = Path(folder) / entry["name"]
    if path.exists():
        return check(path, entry)
    if not download:
        raise FileNotFoundError(f"{path} missing. Use --download or supply --data.")
    path.parent.mkdir(parents=True, exist_ok=True)
    request = Request(entry["url"], headers={"User-Agent": "ALS-reanalysis/3.0"})
    with NamedTemporaryFile(dir=path.parent, delete=False) as dst:
        tmp = Path(dst.name)
    try:
        with urlopen(request, timeout=90) as src, tmp.open("wb") as dst:
            while chunk := src.read(256 * 1024):
                dst.write(chunk)
                require(dst.tell() <= entry["bytes"], "Downloaded file too large")
        check(tmp, entry)
        if not path.exists():
            tmp.replace(path)
        return check(path, entry)
    finally:
        tmp.unlink(missing_ok=True)


def _content(node):
    return "".join(x.text or "" for x in node.findall(".//{*}t"))


class Workbook:
    """Minimal XLSX reader for the pinned inputs. Read cached values, never run formulas."""

    def __init__(self, path):
        self.path = path
        with ZipFile(path) as book:
            names = ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")
            links = {
                x.get("Id"): x.get("Target")
                for x in ET.fromstring(book.read("xl/_rels/workbook.xml.rels"))
            }
            ns = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"
            self.sheets = {x.get("name"): links[x.get(ns + "id")] for x in names}
            self.shared = []
            if "xl/sharedStrings.xml" in book.namelist():
                self.shared = [_content(x) for x in ET.fromstring(book.read("xl/sharedStrings.xml"))]

    def read(self, sheet):
        """Return non-empty cells keyed by one-based row and Excel column name."""
        key = self.sheets[sheet]
        target = key.lstrip("/") if key.startswith("/") else "xl/" + key
        rows = {}
        with ZipFile(self.path) as book, book.open(target) as stream:
            for _, row in ET.iterparse(stream):
                if not row.tag.endswith("}row"):
                    continue
                values = {}
                for cell in row.findall("{*}c"):
                    kind = cell.get("t", "n")
                    value = _content(cell) if kind == "inlineStr" else cell.findtext("{*}v")
                    if value in (None, ""):
                        continue
                    if kind == "s":
                        value = self.shared[int(value)]
                    elif kind == "n":
                        value = float(value)
                    col = re.match("[A-Z]+", cell.get("r")).group()
                    values[col] = value
                if values:
                    rows[int(row.get("r"))] = values
                row.clear()
        return rows
