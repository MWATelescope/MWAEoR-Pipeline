#!/usr/bin/env python
"""
Synthetic check of bin/tilecomb.py: a tile that adds a comb at n x 781.25 ns to its
cross-correlations is found, and no other tile is.

run with `python3 test/test_tilecomb.py` or pytest.
"""

import os
import sys
import tempfile

import numpy as np
from astropy.io import fits

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "bin"))
import tilecomb  # noqa: E402

N_ANT, N_CHAN, CHAN_HZ, F0 = 16, 768, 40e3, 167.04e6


def write_uvfits(path, comb_tile=None, amp=0.0, noise=1.0, n_steps=12, flagged_steps=(0,), seed=1):
    rng = np.random.default_rng(seed)
    a1, a2 = np.triu_indices(N_ANT)
    nbl = len(a1)
    freq = F0 + CHAN_HZ * (np.arange(N_CHAN) + 0.5)
    pos = rng.uniform(-40, 40, size=(N_ANT, 2))
    n_rows = nbl * n_steps
    data = np.zeros((n_rows, 1, 1, N_CHAN, 4, 3), dtype=np.float32)
    uu = np.zeros(n_rows)
    vv = np.zeros(n_rows)
    bl = np.zeros(n_rows)
    date = np.zeros(n_rows)
    # a smooth sky that is the same every step (a few sources, fringing across the band)
    src = rng.uniform(-0.3, 0.3, size=(5, 2))
    flux = rng.uniform(5, 50, size=5)
    for t in range(n_steps):
        sl = slice(t * nbl, (t + 1) * nbl)
        b = pos[a2] - pos[a1]
        uu[sl] = b[:, 0] / 3e8
        vv[sl] = b[:, 1] / 3e8
        bl[sl] = 256 * (a1 + 1) + (a2 + 1)
        date[sl] = t * 2.0 / 86400.0
        for pol in range(2):
            vis = np.zeros((nbl, N_CHAN), complex)
            for s, f in zip(src, flux):
                tau = (b @ s) / 3e8
                vis += f * np.exp(2j * np.pi * np.outer(tau, freq))
            vis += noise * (rng.standard_normal(vis.shape) + 1j * rng.standard_normal(vis.shape))
            if comb_tile is not None:
                hit = (a1 == comb_tile) | (a2 == comb_tile)
                for n in (2, 3, 4):
                    vis[hit] += amp * np.exp(2j * np.pi * (freq - F0) * (n * 781.25e-9 - 20e-9))
            data[sl, 0, 0, :, pol, 0] = vis.real
            data[sl, 0, 0, :, pol, 1] = vis.imag
            data[sl, 0, 0, :, pol, 2] = 0.0 if t in flagged_steps else 1.0
    gd = fits.GroupData(
        data,
        parnames=["UU", "VV", "WW", "BASELINE", "DATE", "DATE", "INTTIM"],
        pardata=[uu, vv, np.zeros(n_rows), bl, np.full(n_rows, 2460942.5), date, np.full(n_rows, 2.0)],
        bitpix=-32,
    )
    hdu = fits.GroupsHDU(gd)
    hdu.header["CTYPE2"], hdu.header["CRVAL2"], hdu.header["CDELT2"] = "COMPLEX", 1.0, 1.0
    hdu.header["CTYPE3"], hdu.header["CRVAL3"], hdu.header["CDELT3"], hdu.header["CRPIX3"] = "STOKES", -5, -1, 1.0
    hdu.header["CTYPE4"], hdu.header["CRVAL4"], hdu.header["CDELT4"], hdu.header["CRPIX4"] = "FREQ", F0, CHAN_HZ, 1.0
    hdu.header["CTYPE5"], hdu.header["CTYPE6"] = "RA", "DEC"
    names = np.array([f"Tile{i:03d}" for i in range(N_ANT)])
    an = fits.BinTableHDU.from_columns([fits.Column(name="ANNAME", format="8A", array=names)], name="AIPS AN")
    fits.HDUList([hdu, an]).writeto(path, overwrite=True)


def run(**kw):
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "prep.uvfits")
        write_uvfits(path, **kw)
        return tilecomb.find_comb_tiles(path, nt=8, max_baseline=300.0, min_baselines=8)


def test_finds_the_tile():
    out = run(comb_tile=3, amp=1.5)
    assert out["status"] == "ok"
    assert out["comb_ants"] == [3], out["comb_ants"]
    assert 0 not in out["steps"], "a fully flagged step must not be used"
    scores = {t["tile"]: t["yy"] for t in out["tiles"]}
    assert scores[3] > 3 * max(v for k, v in scores.items() if k != 3)


def test_clean_data_flags_nothing():
    out = run(comb_tile=None)
    assert out["comb_ants"] == [], out["comb_ants"]
    assert out["max_tile_z"]["yy"] < 2.0


def test_merge_into_metrics():
    import json
    import subprocess

    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "prep.uvfits")
        write_uvfits(path, comb_tile=3, amp=1.5)
        metrics = os.path.join(d, "metrics.json")
        with open(metrics, "w") as f:
            json.dump({"STATUS": "GOOD", "BAD_ANTS": [7]}, f)
        script = os.path.join(os.path.dirname(__file__), "..", "bin", "tilecomb.py")
        subprocess.run([sys.executable, script, path, "--merge-into", metrics, "--min-baselines", "8"], check=True, capture_output=True)
        out = json.load(open(metrics))
        assert out["BAD_ANTS"] == [7] and out["STATUS"] == "GOOD", "existing keys are kept"
        assert out["TILE_COMB"]["comb_ants"] == [3]


def test_all_flagged_is_not_a_failure():
    out = run(comb_tile=None, flagged_steps=tuple(range(12)))
    assert out["comb_ants"] == []
    assert out["status"] != "ok"


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("ok", name)
