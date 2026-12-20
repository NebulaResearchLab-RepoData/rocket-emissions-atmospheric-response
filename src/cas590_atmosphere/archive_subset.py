"""Read selected NetCDF3 fields from NOAA without transferring unrelated model variables."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from email import policy
from email.parser import BytesParser
from io import BytesIO
from math import prod
import re

import numpy as np
import requests
from scipy.io import netcdf_file
import xarray as xr

from . import io

CONTENT_RANGE = re.compile(r"bytes (\d+)-(\d+)/(\d+)")


def _text_attrs(attributes: dict) -> dict:
    """Convert classic NetCDF character attributes like units and calendar to text."""
    return {key: value.decode("utf-8", errors="replace") if isinstance(value, bytes) else value
            for key, value in attributes.items()}


class _HeaderOnly(netcdf_file):
    """Reuse SciPy's NetCDF3 header decoder; do not request the data arrays."""

    def _read_var_array(self):
        if self.fp.read(4) != b"\x00\x00\x00\x0b":
            raise ValueError("Expected a classic NetCDF variable header")
        # Lexicon: metadata contains shape, file byte offset and encoded element type for each field.
        self.__dict__["metadata"] = {item[0]: item for item in (self._read_var() for _ in range(self._unpack_int()))}


def _read_ranges(
    session: requests.Session, url: str, spans: list[tuple[int, int]], etag: str | None = None,
) -> tuple[dict[tuple[int, int], bytes], str | None]:
    """Validate server responses and keep all ranges associated with the same archive revision."""
    headers = {"Range": "bytes=" + ",".join(f"{start}-{end}" for start, end in spans), "Accept-Encoding": "identity"}
    if etag and not etag.startswith("W/"):
        headers["If-Match"] = etag
    with session.get(url, headers=headers, stream=True, timeout=(12, 45)) as response:
        response.raise_for_status()
        if response.status_code != 206 or (etag is not None and response.headers.get("ETag") != etag):
            raise ValueError("Expected an unchanged partial-content response from NOAA")
        content = response.content
        response_etag = response.headers.get("ETag")
        content_type = response.headers.get("Content-Type", "")
        if content_type.startswith("multipart/byteranges"):
            message = BytesParser(policy=policy.default).parsebytes(
                f"Content-Type: {content_type}\r\nMIME-Version: 1.0\r\n\r\n".encode("ascii") + content
            )
            parts = [(p["Content-Range"], p.get_payload(decode=True)) for p in message.iter_parts()]
        else:
            parts = [(response.headers.get("Content-Range"), content)]
    result = {}
    for spec, body in parts:
        match = CONTENT_RANGE.fullmatch(spec or "")
        if not match:
            raise ValueError(f"Unexpected NOAA Content-Range: {spec}")
        start, end, size = map(int, match.groups())
        if end >= size or len(body) != end - start + 1 or (start, end) in result:
            raise ValueError("NOAA returned a truncated or duplicate byte range")
        result[start, end] = body
    if set(result) != set(spans):
        raise ValueError("NOAA did not return the requested disjoint byte ranges")
    # Lexicon: each inclusive span must map to exactly the bytes for that variable and time record.
    return result, response_etag


def open_selected_maloney(case_key: str, fields: list[str]) -> xr.Dataset:
    """Read an exact subset of a published BW case, preferring the existing Drive cache."""
    url = io.MALONEY_REMOTE_FILES[case_key]
    cached = io.get_datasets_dir() / "raw" / "maloney_2022" / url.rsplit("/", 1)[-1]
    if cached.is_file():
        return io.open_maloney_dataset(case_key, variables=fields).assign_attrs(
            cas590_case_key=case_key, cas590_source_url=url,
        )

    initial = (0, 65535)
    with requests.Session() as session:
        first, etag = _read_ranges(session, url, [initial])
        prefix = first[initial]
        with _HeaderOnly(BytesIO(prefix), mmap=False) as archive:
            metadata = archive.__dict__["metadata"]
            archive_attrs = _text_attrs(archive._attributes)
            n_records = archive._recs
        wanted = set(fields)
        if not wanted <= set(metadata):
            raise ValueError(f"NOAA archive lacks requested fields: {sorted(wanted - set(metadata))}")
        for field in tuple(wanted):
            wanted.update(dimension for dimension in metadata[field][1] if dimension in metadata)
        record_size = sum(item[-1] for item in metadata.values() if item[2] and item[2][0] is None)
        variables, arrays, remote = {}, {}, {}
        for name, dimensions, shape, attrs, _, size, dtype, offset, _ in metadata.values():
            if name not in wanted:
                continue
            is_record = bool(shape) and shape[0] is None
            inner = shape[1:] if is_record else shape
            length = prod(inner) * size
            output_shape = (n_records, *inner) if is_record else shape
            arrays[name] = np.empty(output_shape, dtype=dtype)
            for record in range(n_records if is_record else 1):
                begin = int(offset) + record * record_size
                end = begin + length - 1
                target = arrays[name][record:record+1] if is_record else arrays[name]
                if end < len(prefix):
                    target[...] = np.frombuffer(prefix[begin:end+1], dtype=dtype).reshape(target.shape)
                else:
                    remote[begin, end] = target
            variables[name] = xr.Variable(dimensions, arrays[name], attrs=_text_attrs(attrs))
        spans = sorted(remote)
        for position in range(0, len(spans), 112):
            blobs, _ = _read_ranges(session, url, spans[position:position + 112], etag)
            for key, raw in blobs.items():
                target = remote[key]
                target[...] = np.frombuffer(raw, dtype=target.dtype).reshape(target.shape)
    coords = {key: value for key, value in variables.items() if value.dims == (key,)}
    data_vars = {key: value for key, value in variables.items() if key not in coords}
    ds = xr.Dataset(data_vars, coords=coords, attrs=archive_attrs)
    # Lexicon: decode_cf restores calendar/scale/fill metadata exactly as for locally opened NetCDF.
    return xr.decode_cf(ds).assign_attrs(cas590_case_key=case_key, cas590_source_url=url)


def load_selected_maloney(cases: dict[float, str], fields: list[str]) -> dict[float, xr.Dataset]:
    """Read the independent cases concurrently with a small limit on network connections."""
    with ThreadPoolExecutor(max_workers=3) as pool:
        futures = {mass: pool.submit(open_selected_maloney, key, fields) for mass, key in cases.items()}
        return {mass: result.result() for mass, result in futures.items()}
