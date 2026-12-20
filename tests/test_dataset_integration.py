"""Verify that integration does not turn missing data or duplicate totals into measurements."""

import numpy as np
import pandas as pd
import pytest

from cas590_atmosphere import integration, io, preprocessing


def _nasa_month():
    rows = ["V8.7 SBUV MOD Profile Layer Data", "Jan 1970", "Lat Bin Lyrs 1-8"]
    for lo in range(-90, 90, 5):
        hi = lo + 5
        if lo == -90:
            values = [0] * 11
        elif lo == -85:
            values = [0] * 10 + [200]
        else:
            low_layers = [0, 100, 0] if -20 <= lo < 20 else [80, 0, 20]
            values = low_layers + [10] * 7 + [170]
        rows.append(f"{lo} {hi} " + " ".join(map(str, values)))
    return "\n".join(rows)


def test_sbuv_separates_total_only_missing_and_inapplicable_layers():
    data = io.parse_sbuv_monthly(_nasa_month(), "1970-01", "1970-01")
    assert len(data) == 36
    assert not data.loc[0, "observed"]
    assert pd.isna(data.loc[0, "total_ozone_du"])
    assert data.loc[1, "observed"] and not data.loc[1, "profile_observed"]
    assert data.loc[1, "total_ozone_du"] == 200
    assert pd.isna(data.loc[1, "layer_10_du"])
    assert pd.isna(data.loc[14, "layers_01_08_du"])
    assert data.loc[14, "layers_01_09_du"] == 100
    assert data.loc[13, "layers_01_08_du"] == 80
    assert pd.isna(data.loc[13, "layers_01_09_du"])
    # Lexicon: rows 13 and 14 border -20°, where the published layer grouping changes.


def test_sbuv_rejects_missing_months_bins_and_bad_layer_totals():
    text = _nasa_month()
    with pytest.raises(ValueError, match="month sequence"):
        io.parse_sbuv_monthly(text, "1970-01", "1970-02")
    with pytest.raises(ValueError, match="latitude-band block"):
        io.parse_sbuv_monthly(text.rsplit("\n", 1)[0], "1970-01", "1970-01")
    with pytest.raises(ValueError, match="rounding"):
        io.parse_sbuv_monthly(text.replace(" 170", " 171", 1), "1970-01", "1970-01")
    # Lexicon: truncated and internally inconsistent input must not yield an ozone table.


def test_epa_keeps_odp_authorities_and_ranges_separate():
    head = ("<tr><th>Chemical Name</th><th>Lifetime, in years</th>"
            "<th>ODP1 (Montreal Protocol)</th><th>ODP2 (WMO 2011)</th></tr>")
    html = (
        f"<table>{head}<tr><th>Group I</th></tr>"
        "<tr><td>CFC-12 (CCl<sub>2</sub>F<sub>2</sub>)</td><td>100</td><td>1</td><td>0.82</td>"
        "<td></td><td></td><td>75-71-8</td></tr></table>"
        f"<table>{head}<tr><td>HCFC-121 (C2HFCl4)</td><td></td><td>0.01–0.04</td><td></td>"
        "<td></td><td></td><td></td></tr></table>"
    )
    a, b = io.parse_epa_ods(html).to_dict("records")
    assert (a["us_ods_class"], a["molecular_formula"], a["odp1_min"], a["odp2_wmo_min"]) == ("I", "CCl2F2", 1, 0.82)
    assert (b["odp1_min"], b["odp1_max"]) == (0.01, 0.04)
    assert pd.isna(b["atmospheric_lifetime_years"]) and pd.isna(b["odp2_wmo_min"])
    # Lexicon: the min/max fields preserve a range and never substitute WMO values for ODP1.


def test_odgi_ignores_notes_but_requires_every_year(tmp_path):
    p = tmp_path / io.ODGI_CSV
    header = "Year,EESC SUM (ppt),ODGI(new) Antarctic\n"
    records = "".join(f"{year},3500,72\n" for year in range(1992, 2025))
    p.write_text(header + records + '"Notes: test",,\n')
    assert io.load_antarctic_odgi(tmp_path)["year"].tolist() == list(range(1992, 2025))
    p.write_text(header + records.replace("2012,3500,72\n", ""))
    with pytest.raises(ValueError, match="one ODGI record per year"):
        io.load_antarctic_odgi(tmp_path)
    # Lexicon: notes are not observations; a missing year is not silently dropped.


def test_igel_chlorine_mass_keeps_molecular_weights():
    frac = preprocessing.igel_chlorine_mass_fraction
    assert frac("CL2") == 1
    assert frac("CO2") == 0
    assert frac("HCL") == pytest.approx(35.45 / 36.458)
    assert frac("FeCL3") == pytest.approx(3 * 35.45 / (55.845 + 3 * 35.45))
    with pytest.raises(ValueError, match="Unmapped"):
        frac("NaCl")
    # Lexicon: frac is an elemental mass fraction, not an ozone-depletion potential.


def test_igel_profile_keeps_antimeridian_cells_and_rejects_invalid_mass():
    frame = pd.DataFrame({
        "ALTITUDE_MIN": [-0.5], "ALTITUDE_MAX": [0.5],
        "LATITUDE_MIN": [25.5], "LATITUDE_MAX": [26.5],
        "LONGITUDE_MIN": [180.5], "LONGITUDE_MAX": [181.5],
        "species_mass_H2O": [2.0], "species_mass_Total": [2.0],
    })
    species, total = preprocessing.igel_profile_mass(frame)
    assert list(species) == ["H2O"]
    assert total.iloc[0] == 2.0
    with pytest.raises(ValueError, match="non-finite"):
        preprocessing.igel_profile_mass(frame.assign(species_mass_H2O=np.nan))
    # Lexicon: native longitude cells can extend past 180° without having reversed bounds.


def test_save_completion_inputs_links_prepared_tables(tmp_path):
    manifest = pd.DataFrame({"table": ["test_table"], "dataset": ["test"]})
    path = integration.save_completion_inputs(manifest, {"test_table": pd.DataFrame({"x": [2]})}, tmp_path)
    linked = pd.read_csv(path).loc[0, "prepared_file"]
    assert pd.read_csv(tmp_path / linked).loc[0, "x"] == 2
    # Lexicon: the saved manifest uses paths relative to the project root.
