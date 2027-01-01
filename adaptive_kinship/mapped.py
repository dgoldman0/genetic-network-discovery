"""Read selected columns from an immutable packed panel in bounded row blocks."""
from hashlib import sha256
import os
from pathlib import Path
import re
import struct
from zipfile import ZIP_STORED, ZipFile

import numpy as np

from .packed import unpack_dosage


def _stamp(f):
    s = os.fstat(f.fileno())
    return s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns, s.st_ctime_ns


def _header(f, ids, markers, count):
    with ZipFile(f) as z:
        names = z.namelist()
        for key in ("genetic_id", "snp_sha256", "packed_mat"):
            if names.count(key + ".npy") != 1 or key in names:
                raise ValueError(f"Missing or ambiguous {key}")
        with z.open("genetic_id.npy") as member:
            stored = np.lib.format.read_array(member, allow_pickle=False)
        if stored.ndim != 1 or stored.dtype.kind != "U" or stored.tolist() != ids:
            raise ValueError("Roster order mismatch")
        with z.open("snp_sha256.npy") as member:
            declared = np.lib.format.read_array(member, allow_pickle=False)
        if declared.ndim or declared.dtype.kind != "U" or str(declared) != markers:
            raise ValueError("Marker order or alleles changed")
        entry = z.getinfo("packed_mat.npy")
        if entry.compress_type != ZIP_STORED or entry.compress_size != entry.file_size:
            raise ValueError("A stored matrix is required")
        # ZIP64 writers may put different extra fields in the local header
        # and the central directory. Only the local lengths locate the payload.
        f.seek(entry.header_offset)
        sig, _, flags, method, _, _, _, _, _, n, extra = struct.unpack("<4s5H3I2H", f.read(30))
        if sig != b"PK\x03\x04" or flags != entry.flag_bits or flags & 1 or method != ZIP_STORED:
            raise ValueError("Invalid local ZIP header")
        start = entry.header_offset + 30 + n + extra
        with z.open(entry) as member:
            version = np.lib.format.read_magic(member)
            reader = {(1, 0): np.lib.format.read_array_header_1_0,
                      (2, 0): np.lib.format.read_array_header_2_0}.get(version)
            if reader is None:
                raise ValueError("Unsupported NPY header")
            shape, fortran, dtype = reader(member)
            offset = member.tell()
        width = (count + 3) // 4
        if fortran or dtype != np.uint8 or shape != (len(ids), width):
            raise ValueError("Wrong packed matrix layout")
        if (entry.file_size != offset + len(ids) * width
                or start + entry.file_size > os.fstat(f.fileno()).st_size):
            raise ValueError("Wrong packed matrix byte length")
        return start + offset, width


def selected_calls(path, columns, *, ids, marker_count, marker_digest, archive_digest, block_rows):
    """Return uint8 dosages for all assays in the requested zero-based column order.

    Supply ordered, unique genetic IDs, the full unfiltered marker count,
    and trusted lowercase SHA-256 digests of the marker file and panel.npz.
    The archive must stay immutable. Its packed_mat member must be stored
    uncompressed in C order (NPY v1 or v2). Hash and map the same open file.

    Each read-only mapping spans at most block_rows consecutive assays. The
    decoded result occupies len(ids) * len(columns) bytes and retains repeated
    columns. Codes 0, 1 and 2 are dosages and 3 is missing.
    """
    if isinstance(ids, str) or np.ma.isMaskedArray(ids) or np.ma.isMaskedArray(columns):
        raise ValueError("Supply unmasked ID and column vectors")
    ids = list(ids)
    cols = np.asarray(columns)
    if (not ids or any(not isinstance(x, str) or not x.strip() for x in ids)
            or len(set(ids)) != len(ids) or type(marker_count) is not int or marker_count < 1
            or type(block_rows) is not int or block_rows < 1 or cols.ndim != 1
            or cols.dtype.kind not in "ui" or not len(cols) or np.any(cols < 0)
            or np.any(cols >= marker_count)):
        raise ValueError("Invalid rows, columns, marker count or block size")
    for pin in (archive_digest, marker_digest):
        if not isinstance(pin, str) or not re.fullmatch("[0-9a-f]{64}", pin):
            raise ValueError("Expected a lowercase SHA-256 digest")
    with Path(path).open("rb") as f:
        before = _stamp(f)
        h = sha256()
        for block in iter(lambda: f.read(4 << 20), b""):
            h.update(block)
        if h.hexdigest() != archive_digest:
            raise ValueError("Archive digest mismatch")
        offset, width = _header(f, ids, marker_digest, marker_count)
        result = np.empty((len(ids), len(cols)), dtype=np.uint8)
        for start in range(0, len(ids), block_rows):
            n = min(block_rows, len(ids) - start)
            matrix = np.memmap(f, dtype=np.uint8, mode="r", shape=(n, width),
                               offset=offset + start * width)
            result[start:start+n] = unpack_dosage(matrix, np.arange(n), cols)
            del matrix
        if _stamp(f) != before:
            raise ValueError("Archive changed during access")
    return result
