"""Fetch only the Figure 6 supporting workbook, Mendeley Data v1, CC BY 4.0.

Tremblay et al., https://doi.org/10.17632/kzmcprftmr.1 (Figure 6.zip).
A fixed 208,201 bytes in total, via HTTPS Range. No full-download fallback.
The two range hashes and member hash are local audit digests, not the
publisher's full archive digest. Never execute spreadsheet content.
"""

import hashlib
import io
import zipfile
from pathlib import Path
from urllib.parse import urlsplit
from urllib.request import Request, urlopen

URL = (
    "https://data.mendeley.com/public-files/datasets/kzmcprftmr/files/"
    "9b26a757-20cc-4a4c-86d0-d3288c971fc5/file_downloaded"
)
SIZE = 9450756340
MEMBER = "Figure 6/Analysis and Supporting Data Values_Figure 6.xlsx"
SHA256 = "58afee44f7e62f0bcf72451eb34711db8011430de458e3ac278ea44adb553726"
# ZIP64 central directory to EOF, then only the target member's local
# header, name, extra data and compressed body. Inclusive start, byte count.
RANGES = (
    (
        9450712688,
        43652,
        "ce148f57f19d89290095db8ec7df12abae8095f7cc38a0dd4098fe2af1c49605",
    ),
    (71, 164549, "8ae4d821677930e743e979b25b62403e323dc63c4aec500c38ef494e45687205"),
)


def fetch_part(start, n):
    span = f"{start}-{start + n - 1}"
    req = Request(
        URL,
        headers={
            "Range": "bytes=" + span,
            "Accept-Encoding": "identity",
            "User-Agent": "open-figure-audit/1.0",
        },
    )
    with urlopen(req, timeout=25) as reply:
        h = reply.headers
        if (
            reply.status != 206
            or urlsplit(reply.geturl()).scheme != "https"
            or h.get("Content-Range") != f"bytes {span}/{SIZE}"
            or int(h.get("Content-Length", n)) != n
            or h.get("Content-Encoding", "identity") != "identity"
        ):
            raise ValueError(
                "Exact HTTPS range unavailable. Stopping without a full download."
            )
        return reply.read(n + 1)


class TwoRanges(io.RawIOBase):
    """A seekable, read-only view restricted to reviewed archive byte ranges."""

    def __init__(self, get):
        super().__init__()
        self.pos = 0
        self.parts = []
        for start, n, digest in RANGES:
            data = get(start, n)
            if len(data) != n or hashlib.sha256(data).hexdigest() != digest:
                raise ValueError("Archive portion changed or was truncated")
            self.parts.append((start, data))

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, offset, whence=0):
        pos = (0, self.pos, SIZE)[whence] + offset
        if not 0 <= pos <= SIZE:
            raise ValueError("Invalid ZIP offset")
        self.pos = pos
        return pos

    def read(self, n=-1):
        start = self.pos
        stop = SIZE if n < 0 else min(start + n, SIZE)
        for at, b in self.parts:
            if at <= start and stop <= at + len(b):
                self.pos = stop
                return b[start - at : stop - at]
        raise ValueError("Requested unapproved ZIP range")


def workbook(get=fetch_part):
    with TwoRanges(get) as file, zipfile.ZipFile(file) as archive:
        info = archive.getinfo(MEMBER)
        if (
            len(archive.infolist()) != 280
            or info.header_offset != 71
            or info.file_size != 178080
            or info.compress_size != 164429
            or info.compress_type != zipfile.ZIP_DEFLATED
            or info.flag_bits & 1
        ):
            raise ValueError("Unexpected archive member")
        data = archive.read(info)  # ZIP CRC checked by zipfile.
        if len(data) != info.file_size or hashlib.sha256(data).hexdigest() != SHA256:
            raise ValueError("Unexpected spreadsheet bytes")
        return data


def obtain(folder, download, entry):
    """Only this manifest entry uses a small member of a much larger ZIP."""
    from junction.sources import check

    path = Path(folder) / entry["name"]
    if not path.exists():
        if not download:
            raise FileNotFoundError(f"{path} missing. Use --download or supply --data.")
        data = workbook()
        path.parent.mkdir(exist_ok=True, parents=True)
        with path.open("xb") as target:
            target.write(data)
    return check(path, entry)
