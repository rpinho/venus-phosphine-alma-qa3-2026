"""Pure-Python/NumPy I/O for ALMA FITS cubes and Greaves et al. (2020) xlsx source data."""
from __future__ import annotations

import pathlib
import struct
import zipfile
import xml.etree.ElementTree as ET
from typing import Dict, Optional, Tuple

import numpy as np

from .line_models import C_KMS, PH3_FREQ_GHZ


def _parse_fits_card_value(card: str) -> object:
    """Parse a single 80-char FITS header card value, preserving '/' inside quoted strings."""
    val_raw = card[10:].lstrip()
    if val_raw.startswith("'"):
        # Parse FITS single-quoted string ('' inside string represents literal ')
        i = 1
        chars = []
        while i < len(val_raw):
            if val_raw[i] == "'":
                if i + 1 < len(val_raw) and val_raw[i + 1] == "'":
                    chars.append("'")
                    i += 2
                    continue
                break
            chars.append(val_raw[i])
            i += 1
        return "".join(chars).strip()
    val_part = val_raw.split("/")[0].strip()
    if val_part in ("T", "F"):
        return val_part == "T"
    try:
        return int(val_part)
    except ValueError:
        try:
            return float(val_part)
        except ValueError:
            return val_part


def _read_header_dict(f) -> Dict[str, object]:
    header: Dict[str, object] = {}
    while True:
        block = f.read(2880)
        if not block:
            raise ValueError("Unexpected EOF while reading FITS header")
        done = False
        for i in range(0, 2880, 80):
            card = block[i : i + 80].decode("ascii", errors="ignore")
            if card.startswith("END ") or card.strip() == "END":
                done = True
                break
            if "=" in card[:10]:
                key = card[:8].strip()
                header[key] = _parse_fits_card_value(card)
        if done:
            break
    return header


def read_fits_cube(path: str | pathlib.Path) -> Tuple[Dict[str, object], np.ndarray]:
    """Read a primary FITS HDU (BITPIX=-32) into (header_dict, ndarray)."""
    path = pathlib.Path(path)
    with open(path, "rb") as f:
        header = _read_header_dict(f)
        bitpix = int(header["BITPIX"])
        if bitpix != -32:
            raise ValueError(f"Unsupported BITPIX={bitpix} in {path}; expected -32")
        naxis = int(header["NAXIS"])
        dims = [int(header[f"NAXIS{k}"]) for k in range(1, naxis + 1)]
        n_elem = int(np.prod(dims))
        raw = f.read(n_elem * 4)
        if len(raw) != n_elem * 4:
            raise ValueError(f"Truncated FITS data in {path}: got {len(raw)} bytes, expected {n_elem*4}")
    arr = np.frombuffer(raw, dtype=">f4").astype(np.float64)
    bscale = float(header.get("BSCALE", 1.0))
    bzero = float(header.get("BZERO", 0.0))
    if bscale != 1.0 or bzero != 0.0:
        arr = arr * bscale + bzero
    # FITS stores axis 1 fastest -> C-order shape is reversed dims
    arr = arr.reshape(tuple(reversed(dims)))
    return header, arr


def read_fits_beams_arcsec(path: str | pathlib.Path) -> Optional[Tuple[np.ndarray, np.ndarray]]:
    """Read per-channel (bmaj_arcsec, bmin_arcsec) from ALMA CASAMBM BEAMS BINTABLE, or primary BMAJ/BMIN.

    Returns None if neither BEAMS BINTABLE nor primary BMAJ/BMIN cards exist.
    """
    path = pathlib.Path(path)
    with open(path, "rb") as f:
        hdr = _read_header_dict(f)
        bitpix = abs(int(hdr["BITPIX"])) // 8
        naxis = int(hdr["NAXIS"])
        dims = [int(hdr[f"NAXIS{k}"]) for k in range(1, naxis + 1)]
        data_bytes = int(np.prod(dims)) * bitpix
        pad = (2880 - (data_bytes % 2880)) % 2880
        f.seek(data_bytes + pad, 1)

        # Check for following BEAMS BINTABLE extension
        pos = f.tell()
        peek = f.read(16)
        if peek.startswith(b"XTENSION="):
            f.seek(pos)
            ext_hdr = _read_header_dict(f)
            if str(ext_hdr.get("EXTNAME", "")).strip() == "BEAMS":
                n_rows = int(ext_hdr["NAXIS2"])
                row_bytes = int(ext_hdr["NAXIS1"])
                if row_bytes != 20:
                    raise ValueError(f"Unexpected BEAMS row size {row_bytes} in {path}")
                raw = f.read(n_rows * row_bytes)
                nchan = int(ext_hdr.get("NCHAN", n_rows))
                bmaj = np.full(nchan, np.nan, dtype=np.float64)
                bmin = np.full(nchan, np.nan, dtype=np.float64)
                for r in range(n_rows):
                    maj, mn, _bpa, chan, pol = struct.unpack_from(">fffii", raw, r * 20)
                    if pol == 0 and 0 <= chan < nchan:
                        bmaj[chan] = float(maj)
                        bmin[chan] = float(mn)
                if np.all(np.isfinite(bmaj)) and np.all(np.isfinite(bmin)):
                    return bmaj, bmin

        # Fallback: primary header BMAJ / BMIN (in degrees -> arcsec)
        if "BMAJ" in hdr and "BMIN" in hdr:
            bmaj_a = float(hdr["BMAJ"]) * 3600.0
            bmin_a = float(hdr["BMIN"]) * 3600.0
            n3 = int(hdr.get("NAXIS3", 1))
            return np.full(n3, bmaj_a, dtype=np.float64), np.full(n3, bmin_a, dtype=np.float64)
    return None


def fits_freq_axis_ghz(header: Dict[str, object]) -> np.ndarray:
    """Return channel frequencies in GHz from FITS axis 3 WCS cards."""
    n3 = int(header["NAXIS3"])
    crval3 = float(header["CRVAL3"])
    cdelt3 = float(header["CDELT3"])
    crpix3 = float(header["CRPIX3"])
    idx = np.arange(1, n3 + 1, dtype=np.float64)
    freq_hz = crval3 + (idx - crpix3) * cdelt3
    return freq_hz * 1e-9


def extract_alma_disk_spectrum(
    cube_path: str | pathlib.Path,
    cont_path: str | pathlib.Path,
    rest_freq_ghz: float = PH3_FREQ_GHZ,
    disk_frac: float = 0.20,
    disk_frac_max: Optional[float] = None,
    trim_edge_channels: int = 4,
) -> Dict[str, np.ndarray | float | int]:
    """Extract Venus disk-integrated line-to-continuum (l:c) spectrum from ALMA QA3 FITS cube.

    Disk mask is defined strictly from the continuum image (blind to spectral channels).
    Returns velocity sorted ascending (km/s), l:c = S_disk(v)/median(S_disk) - 1, and metadata.
    """
    _, cont = read_fits_cube(cont_path)
    cont2d = cont[0, 0] if cont.ndim == 4 else cont
    finite_cont = np.isfinite(cont2d)
    peak_cont = float(np.nanmax(cont2d))
    mask = finite_cont & (cont2d >= disk_frac * peak_cont)
    if disk_frac_max is not None:
        mask = mask & (cont2d < disk_frac_max * peak_cont)
    n_pix = int(np.sum(mask))
    if n_pix == 0:
        raise ValueError("Empty Venus disk mask")

    hdr, cube = read_fits_cube(cube_path)
    cube3d = cube[0] if cube.ndim == 4 else cube  # (n_chan, ny, nx)
    freq_ghz = fits_freq_axis_ghz(hdr)
    # Radio velocity definition: v = c * (f0 - f) / f0
    v_kms = C_KMS * (rest_freq_ghz - freq_ghz) / rest_freq_ghz

    # Sum over disk mask per channel (ignoring any NaN pixels)
    masked_cube = cube3d[:, mask]
    s_disk = np.nansum(masked_cube, axis=1)

    # Exact synthesized-beam area correction (Jy/beam -> Jy ratio):
    # F_line(ch)/F_cont = (s_disk(ch)/s_cont_disk) * (Omega_cont / Omega_line(ch))
    cont_beams = read_fits_beams_arcsec(cont_path)
    cube_beams = read_fits_beams_arcsec(cube_path)
    if cont_beams is not None and cube_beams is not None and len(cube_beams[0]) == len(s_disk):
        omega_cont = float(cont_beams[0][0] * cont_beams[1][0])
        omega_line = cube_beams[0] * cube_beams[1]
        beam_ratio = omega_cont / omega_line
    else:
        beam_ratio = np.ones_like(s_disk, dtype=np.float64)

    # Sort ascending by velocity
    order = np.argsort(v_kms)
    v_kms = v_kms[order]
    freq_ghz = freq_ghz[order]
    s_disk = s_disk[order]
    beam_ratio = beam_ratio[order]

    # Trim edge channels where correlator roll-off occurs
    if trim_edge_channels > 0:
        sl = slice(trim_edge_channels, len(v_kms) - trim_edge_channels)
        v_kms = v_kms[sl]
        freq_ghz = freq_ghz[sl]
        s_disk = s_disk[sl]
        beam_ratio = beam_ratio[sl]

    s_cont_disk = float(np.nansum(cont2d[mask]))
    if s_cont_disk <= 0:
        raise ValueError(f"Non-positive continuum flux sum: {s_cont_disk}")
    # ALMA QA3 line cubes are continuum-subtracted (uvcontsub), so |median(s_disk)| << s_cont_disk.
    is_cont_sub = abs(float(np.median(s_disk))) < 0.05 * s_cont_disk
    ratio = (s_disk / s_cont_disk) * beam_ratio
    lc = ratio if is_cont_sub else (ratio - 1.0)
    return {
        "v_kms": v_kms,
        "freq_ghz": freq_ghz,
        "lc": lc,
        "s_disk": s_disk,
        "cont_level": s_cont_disk,
        "beam_area_ratio_median": float(np.median(beam_ratio)),
        "is_cont_sub": is_cont_sub,
        "n_pix": n_pix,
        "peak_cont": peak_cont,
    }


def _read_xlsx_sheet1_columns(path: str | pathlib.Path) -> Dict[str, list]:
    """Read Sheet1 of an xlsx file into a dict mapping Excel column letter -> list of (row_idx, val)."""
    with zipfile.ZipFile(path) as z:
        ns = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
        ss = []
        if "xl/sharedStrings.xml" in z.namelist():
            sst = ET.fromstring(z.read("xl/sharedStrings.xml"))
            ss = ["".join(t.text or "" for t in si.findall(".//s:t", ns)) for si in sst.findall("s:si", ns)]
        sh = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
        cols: Dict[str, list] = {}
        for row in sh.findall(".//s:row", ns):
            r_idx = int(row.attrib["r"])
            for c in row.findall("s:c", ns):
                ref = c.attrib["r"]
                col_let = "".join(ch for ch in ref if ch.isalpha())
                t = c.attrib.get("t")
                v = c.find("s:v", ns)
                if v is None:
                    continue
                val = ss[int(v.text)] if t == "s" else float(v.text)
                cols.setdefault(col_let, []).append((r_idx, val))
    return cols


def load_greaves2020_jcmt(path: str | pathlib.Path) -> Dict[str, np.ndarray]:
    """Load Greaves et al. (2020) Fig 1b JCMT 2017 spectrum (v_kms, lc, lc_err)."""
    cols = _read_xlsx_sheet1_columns(path)
    v = np.array([val for r, val in cols["A"] if r >= 4], dtype=np.float64)
    lc = np.array([val for r, val in cols["B"] if r >= 4], dtype=np.float64)
    err = np.array([val for r, val in cols["C"] if r >= 4], dtype=np.float64)
    order = np.argsort(v)
    return {"v_kms": v[order], "lc": lc[order], "lc_err": err[order]}


def load_greaves2020_alma(path: str | pathlib.Path) -> Dict[str, Dict[str, np.ndarray]]:
    """Load Greaves et al. (2020) Fig 2a & 2b pre-QA3 ALMA 2019 spectra."""
    cols = _read_xlsx_sheet1_columns(path)
    panels = {
        "fig2a_full_disk": ("A", "B"),
        "fig2b_bottom_polar": ("D", "E"),
        "fig2b_middle_equatorial": ("G", "H"),
        "fig2b_top_midlat_binned": ("J", "K"),
        "fig2b_top_midlat_unbinned": ("M", "N"),
    }
    out: Dict[str, Dict[str, np.ndarray]] = {}
    for name, (cv, cy) in panels.items():
        v_map = {r: val for r, val in cols[cv] if r >= 4}
        y_map = {r: val for r, val in cols[cy] if r >= 4}
        rows = sorted(set(v_map).intersection(y_map))
        v = np.array([v_map[r] for r in rows], dtype=np.float64)
        y = np.array([y_map[r] for r in rows], dtype=np.float64)
        order = np.argsort(v)
        out[name] = {"v_kms": v[order], "lc": y[order]}
    return out
