"""Verify NOAA multipart handling without requiring external network access."""

import numpy as np
import pytest
from scipy.io import netcdf_file

from cas590_atmosphere import archive_subset as subset


def test_header_parsing_does_not_read_interleaved_records(tmp_path):
    """The classic header exposes positions and encoding without materializing fields."""
    path = tmp_path / "small.nc"
    with netcdf_file(path, mode="w", version=2) as ds:
        ds.createDimension("time", None)
        ds.createDimension("lev", 2)
        clock = ds.createVariable("time", "f8", ("time",))
        clock[:] = [1, 2]
        field = ds.createVariable("T", "f4", ("time", "lev"))
        field.units = "K"
        field[:] = [[220, 260], [223, 259]]
    with subset._HeaderOnly(path, mmap=False) as read:
        t = read.__dict__["metadata"]["T"]
        assert t[2] == (None, 2) and read._recs == 2
        assert subset._text_attrs(t[3]) == {"units": "K"}
    # Lexicon: the unlimited first dimension marks a record-interleaved variable.


def test_multipart_ranges_preserve_binary_bytes_and_reject_mismatch():
    """Response parts must match requested byte offsets and preserve non-ASCII values."""
    first = np.arange(10, dtype=">i4").tobytes() + b"\x00\xff"
    second = b"\xfd\xff\x00"

    class Response:
        status_code = 206
        headers = {"Content-Type": "multipart/byteranges; boundary=TEST", "ETag": '"abc"'}
        content = (b"--TEST\r\nContent-Range: bytes 0-41/100\r\n\r\n" + first
                   + b"\r\n--TEST\r\nContent-Range: bytes 60-62/100\r\n\r\n" + second + b"\r\n--TEST--\r\n")

        def __enter__(self):
            return self

        def __exit__(self, *_):
            pass

        def raise_for_status(self):
            pass

    class Session:
        def get(self, *_args, **_kwargs):
            return Response()

    result, tag = subset._read_ranges(Session(), "test", [(0, 41), (60, 62)], '"abc"')
    assert tag == '"abc"' and result == {(0, 41): first, (60, 62): second}
    with pytest.raises(ValueError, match="disjoint"):
        subset._read_ranges(Session(), "test", [(0, 41), (60, 61)], '"abc"')
    # Lexicon: MIME boundaries are removed without changing any record bytes.
