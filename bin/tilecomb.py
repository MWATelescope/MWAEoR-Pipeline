#!/usr/bin/env python

"""
Find tiles that add a coarse-channel-periodic comb to their cross-correlations.

Symptom (observed on EoR1 2025-09-24, tiles HexS25 to HexS28): the delay spectrum of every baseline
that includes the tile has lines at n x 781.25 ns (n x 1 / 1.28 MHz), beyond where the sky can be.
CHIPS turns them into horizontal ridges in the 2D power spectrum, flat in k_perp, that no
calibration, flagging or gridding stage creates, so the tiles have to be found in the prep data.

The test, per polarisation:

1. read the first `--nt` time steps of the prep uvfits (the signal is steady, so a few steps are
   enough and the 40 GB file is never read in full).
2. for each baseline shorter than `--max-baseline`, remove the smooth sky with a running mean over
   about one coarse channel, and form the cross power of the mean of the even steps with the mean
   of the odd steps. Thermal noise is independent in the two means, so it does not bias the
   result; only something that repeats from step to step survives.
3. at each comb delay n x 1.28 MHz^-1 (orders `--orders`, only those beyond the horizon of the
   baseline) sum the cross power over a window of +-`--half-width` delay bins, and subtract the
   neighbouring bins. The same sum at the delays half way between the comb lines gives the null
   scatter of that baseline, so the score z_b is in units of that scatter.
4. a tile's score is the median z_b over all baselines that include it. A tile that injects the
   comb raises all of its baselines; one bad partner raises only one of a good tile's baselines,
   which the median ignores.

usage:

    tilecomb.py prep.uvfits --out tilecomb.json --tsv tilecomb_tiles.tsv

in the pipeline it runs inside prepVisQA, after run_prepvisqa.py, on the prep file that task already
has, and adds its result to that task's metrics json as TILE_COMB (--merge-into).
"""

import json
import sys
from argparse import ArgumentParser
from os.path import basename

import numpy as np
from astropy.io import fits

C_LIGHT = 299792458.0
COARSE_HZ = 1.28e6
# Stokes codes of the linear polarisations in uvfits
STOKES_XX, STOKES_YY = -5, -6
TAB, NL = chr(9), chr(10)


def get_parser():
    parser = ArgumentParser(description=__doc__.strip().split(chr(10) * 2)[0])
    parser.add_argument("uvfits", help="prep uvfits (all baselines, autos allowed)")
    parser.add_argument("--out", help="output json", default=None)
    parser.add_argument("--tsv", help="per tile, per pol scores, one row each", default=None)
    parser.add_argument("--merge-into", help="add the result to this json (prepVisQA's metrics) under the key TILE_COMB", default=None)
    parser.add_argument("--nt", type=int, default=8, help="time steps to use (even, at least 4)")
    parser.add_argument("--scan", type=int, default=60, help="how many leading time steps to look through for ones with data")
    parser.add_argument("--max-baseline", type=float, default=300.0, help="metres")
    parser.add_argument("--orders", type=int, nargs="+", default=[2, 3, 4, 5, 6], help="comb orders n")
    parser.add_argument("--half-width", type=int, default=3, help="delay bins either side of a line")
    parser.add_argument("--margin-ns", type=float, default=300.0, help="comb must lie this far beyond the baseline's horizon")
    parser.add_argument("--min-baselines", type=int, default=20, help="fewest usable baselines to score a tile")
    parser.add_argument("--z-threshold", type=float, default=3.0, help="tile median z above which it is listed in comb_ants")
    parser.add_argument("--min-frac", type=float, default=0.5, help="and this share of the tile's baselines must have z above 2")
    return parser


def header_length(path):
    """bytes of the primary header, found by scanning for the END card"""
    with open(path, "rb") as f:
        blocks = 0
        while True:
            block = f.read(2880)
            if len(block) < 2880:
                raise ValueError(f"{path}: no END card in primary header")
            blocks += 1
            cards = [block[i : i + 80] for i in range(0, 2880, 80)]
            if any(card[:8] == b"END     " for card in cards):
                return blocks * 2880


class Groups:
    """random groups uvfits, read by row range without loading the file"""

    def __init__(self, path):
        hdr = fits.getheader(path, 0)
        self.path = path
        self.npar = hdr["PCOUNT"]
        ptypes = [str(hdr[f"PTYPE{i + 1}"]).strip().upper() for i in range(self.npar)]
        self.col_baseline = ptypes.index("BASELINE")
        self.col_uv = (ptypes.index("UU"), ptypes.index("VV"))
        self.col_date = [i for i, p in enumerate(ptypes) if p == "DATE"]
        dims = [hdr[f"NAXIS{i}"] for i in range(2, hdr["NAXIS"] + 1)]
        ctypes = [str(hdr[f"CTYPE{i}"]).strip().upper() for i in range(2, hdr["NAXIS"] + 1)]
        if ctypes[:3] != ["COMPLEX", "STOKES", "FREQ"] or any(d != 1 for d in dims[3:]):
            raise ValueError(f"{path}: unexpected axes {ctypes} {dims}")
        self.n_stokes, self.n_chan = dims[1], dims[2]
        self.chan_hz = abs(float(hdr["CDELT4"]))
        self.stokes = [int(hdr["CRVAL3"] + hdr["CDELT3"] * (i + 1 - hdr.get("CRPIX3", 1))) for i in range(self.n_stokes)]
        self.row_floats = self.npar + 3 * self.n_stokes * self.n_chan
        self.offset = header_length(path)
        with open(path, "rb") as f:
            f.seek(0, 2)
            size = f.tell()
        self.n_rows = min(hdr["GCOUNT"], (size - self.offset) // (4 * self.row_floats))
        self.mm = np.memmap(path, dtype=">f4", mode="r", offset=self.offset, shape=(self.n_rows, self.row_floats))
        # the antenna table sits after the data, so a truncated file (tests) has none
        try:
            with fits.open(path, memmap=True) as hdul:
                an = hdul["AIPS AN"].data
                self.names = [str(n).strip() for n in an["ANNAME"]]
                self.n_ant = len(an)
        except Exception:
            self.names = []
            self.n_ant = None

    def date(self, rows):
        return sum(np.asarray(self.mm[rows, c], dtype=np.float64) for c in self.col_date)

    def rows_per_step(self):
        """rows before the date first changes (time-major files)"""
        d0 = self.date(0)
        if self.n_ant:
            guess = self.n_ant * (self.n_ant + 1) // 2
            if guess < self.n_rows and self.date(guess) != d0 and self.date(guess - 1) == d0:
                return guess
        step = 4096
        for start in range(0, self.n_rows, step):
            d = self.date(slice(start, min(start + step, self.n_rows)))
            changed = np.nonzero(d != d0)[0]
            if len(changed):
                return start + int(changed[0])
        raise ValueError(f"{self.path}: only one time step in file")

    def valid_fraction(self, t, nbl, n_rows=256):
        """unflagged share of a step, from a spread of rows and a few channels"""
        rows = t * nbl + np.linspace(0, nbl - 1, n_rows).astype(int)
        chans = np.linspace(0, self.n_chan - 1, 5).astype(int)
        frac = []
        for stokes in range(min(2, self.n_stokes)):
            cols = self.npar + (chans * self.n_stokes + stokes) * 3 + 2
            w = np.asarray(self.mm[np.ix_(rows, cols)])
            frac.append(np.mean(w > 0))
        return float(np.mean(frac))

    def step(self, t, nbl):
        """params (nbl, npar) and data (nbl, n_chan, n_stokes, 3) of time step t"""
        block = np.asarray(self.mm[t * nbl : (t + 1) * nbl], dtype=np.float32)
        par = block[:, : self.npar].astype(np.float64)
        data = block[:, self.npar :].reshape(nbl, self.n_chan, self.n_stokes, 3)
        return par, data


def running_mean(x, ok, width):
    """running mean of x over the samples where ok, along the last axis, edges use what is there"""
    kernel = np.ones(width)
    num = np.apply_along_axis(lambda r: np.convolve(r, kernel, mode="same"), -1, x * ok)
    den = np.apply_along_axis(lambda r: np.convolve(r, kernel, mode="same"), -1, ok.astype(np.float32))
    return num / np.maximum(den, 1)


def taper(n):
    """Blackman-Harris"""
    k = np.arange(n)
    a = (0.35875, 0.48829, 0.14128, 0.01168)
    return a[0] - a[1] * np.cos(2 * np.pi * k / (n - 1)) + a[2] * np.cos(4 * np.pi * k / (n - 1)) - a[3] * np.cos(6 * np.pi * k / (n - 1))


def window_sums(power, centres, half):
    """sum of power over centre-half..centre+half for each centre (rows are baselines)"""
    return np.stack([power[:, c - half : c + half + 1].sum(axis=1) for c in centres], axis=1)


def baseline_scores(even, odd, ok_even, ok_odd, length_m, chan_hz, orders, half, margin_ns):
    """z_b per baseline: comb cross power in units of the scatter at the delays between the lines"""
    n_bl, n_chan = even.shape
    width = max(3, int(round(COARSE_HZ / chan_hz)) + 1)
    res = []
    for v, ok in ((even, ok_even), (odd, ok_odd)):
        res.append((v - running_mean(v, ok, width)) * ok)
    tap = taper(n_chan)
    f_even = np.fft.fft(res[0] * tap, axis=1)
    f_odd = np.fft.fft(res[1] * tap, axis=1)
    cross = (f_even * f_odd.conj()).real[:, : n_chan // 2]
    period = n_chan * chan_hz / COARSE_HZ  # comb spacing in delay bins
    bin_ns = 1e9 / (n_chan * chan_hz)
    # reference bins must stay clear of the neighbouring comb lines, half a period (12 bins) away
    ref_gap = half + 2
    ref_n = 4
    horizon_ns = length_m / C_LIGHT * 1e9

    def excess(centre):
        """window sum minus the same number of neighbouring bins, for every baseline"""
        c = int(round(centre))
        win = cross[:, c - half : c + half + 1].sum(axis=1)
        ref = np.concatenate([cross[:, c - ref_gap - ref_n : c - ref_gap], cross[:, c + ref_gap + 1 : c + ref_gap + 1 + ref_n]], axis=1)
        return win - ref.mean(axis=1) * (2 * half + 1)

    top = n_chan // 2 - (ref_gap + ref_n + 2)
    comb = np.zeros(n_bl)
    used = np.zeros(n_bl)
    for n in orders:
        centre = n * period
        if centre > top or centre < half + ref_gap + ref_n + 1:
            continue
        allowed = n * bin_ns * period > horizon_ns + margin_ns
        comb += np.where(allowed, excess(centre), 0.0)
        used += allowed
    null = []
    m = 1
    while True:
        centre = (m + 0.5) * period
        if centre > top:
            break
        if centre * bin_ns > 1500.0:  # beyond where the foreground tail matters for the shortest baselines
            null.append(excess(centre))
        m += 1
    null = np.stack(null, axis=1)
    scatter = null.std(axis=1, ddof=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        z = comb / (scatter * np.sqrt(np.maximum(used, 1)))
    z[(used == 0) | (scatter <= 0) | ~np.isfinite(z)] = np.nan
    return z


def find_comb_tiles(path, nt=8, scan=60, max_baseline=300.0, orders=(2, 3, 4, 5, 6), half_width=3, margin_ns=300.0, min_baselines=20, z_threshold=3.0, min_frac=0.5):
    g = Groups(path)
    nt -= nt % 2
    if nt < 4:
        raise ValueError("need at least 4 time steps")
    nbl = g.rows_per_step()
    n_steps = g.n_rows // nbl
    if n_steps < 4:
        raise ValueError(f"{path}: fewer than 4 complete time steps")
    fracs = [g.valid_fraction(t, nbl) for t in range(min(n_steps, scan))]
    good = [t for t, f in enumerate(fracs) if f > 0.2 and f > 0.5 * max(fracs)]
    base_out = {"uvfits": basename(path), "chan_hz": g.chan_hz, "n_chan": g.n_chan, "max_baseline_m": max_baseline, "orders": list(orders), "z_threshold": z_threshold, "min_frac": min_frac}
    if len(good) < 4:
        return {**base_out, "status": f"only {len(good)} time steps with data in the first {len(fracs)}", "steps": [], "comb_ants": [], "n_comb_ants": 0, "max_tile_z": {}, "median_tile_z": {}, "tiles": []}
    steps = good[:nt]
    steps = steps[: len(steps) - len(steps) % 2]
    pol_index = {name: g.stokes.index(code) for name, code in (("xx", STOKES_XX), ("yy", STOKES_YY)) if code in g.stokes}
    sums = {p: [np.zeros((nbl, g.n_chan), np.complex64) for _ in range(2)] for p in pol_index}
    counts = {p: [np.zeros((nbl, g.n_chan), np.float32) for _ in range(2)] for p in pol_index}
    base = None
    for k, t in enumerate(steps):
        par, data = g.step(t, nbl)
        if base is None:
            base = par
        for p, i in pol_index.items():
            vis = data[:, :, i, 0] + 1j * data[:, :, i, 1]
            ok = (data[:, :, i, 2] > 0) & np.isfinite(vis)
            sums[p][k % 2] += np.where(ok, vis, 0)
            counts[p][k % 2] += ok
    bl = base[:, g.col_baseline].astype(int)
    a1, a2 = bl // 256 - 1, bl % 256 - 1
    length = np.hypot(base[:, g.col_uv[0]], base[:, g.col_uv[1]]) * C_LIGHT
    sel = (a1 != a2) & (length < max_baseline)
    tiles = {}
    for p in pol_index:
        means = [sums[p][k][sel] / np.maximum(counts[p][k][sel], 1) for k in range(2)]
        oks = [(counts[p][k][sel] > 0).astype(np.float32) for k in range(2)]
        z = baseline_scores(means[0], means[1], oks[0], oks[1], length[sel], g.chan_hz, orders, half_width, margin_ns)
        for tile in range(int(max(a1.max(), a2.max())) + 1):
            mine = (a1[sel] == tile) | (a2[sel] == tile)
            vals = z[mine & np.isfinite(z)]
            rec = tiles.setdefault(tile, {"tile": tile, "name": g.names[tile] if tile < len(g.names) else ""})
            if len(vals) >= min_baselines:
                rec[p] = float(np.median(vals))
                rec[p + "_frac2"] = float(np.mean(vals > 2.0))
            else:
                rec[p] = None
                rec[p + "_frac2"] = None
            rec[p + "_nbl"] = int(len(vals))
    scores = {p: [r[p] for r in tiles.values() if r.get(p) is not None] for p in pol_index}
    comb_ants = sorted(
        t
        for t, r in tiles.items()
        if any(r.get(p) is not None and r[p] > z_threshold and r[p + "_frac2"] > min_frac for p in pol_index)
    )
    out = {
        **base_out,
        "status": "ok",
        "steps": steps,
        "comb_ants": comb_ants,
        "n_comb_ants": len(comb_ants),
        "max_tile_z": {p: (max(v) if v else None) for p, v in scores.items()},
        "median_tile_z": {p: (float(np.median(v)) if v else None) for p, v in scores.items()},
        "tiles": [tiles[t] for t in sorted(tiles)],
    }
    return out


def main():
    args = get_parser().parse_args()
    try:
        result = find_comb_tiles(
            args.uvfits,
            nt=args.nt,
            scan=args.scan,
            max_baseline=args.max_baseline,
            orders=args.orders,
            half_width=args.half_width,
            margin_ns=args.margin_ns,
            min_baselines=args.min_baselines,
            z_threshold=args.z_threshold,
            min_frac=args.min_frac,
        )
    except Exception as e:  # a QA that cannot run must not stop the observation
        result = {"uvfits": basename(args.uvfits), "status": f"error: {type(e).__name__}: {e}", "steps": [], "comb_ants": [], "n_comb_ants": 0, "max_tile_z": {}, "median_tile_z": {}, "tiles": []}
    if args.out:
        with open(args.out, "w") as f:
            json.dump(result, f, indent=1)
    if args.merge_into:
        with open(args.merge_into) as f:
            metrics = json.load(f)
        metrics["TILE_COMB"] = result
        with open(args.merge_into, "w") as f:
            json.dump(metrics, f, indent=1)
    if args.tsv:
        with open(args.tsv, "w") as f:
            f.write(TAB.join(["UVFITS", "TILE", "NAME", "POL", "Z", "FRAC_ABOVE_2", "NBL", "COMB"]) + NL)
            for rec in result["tiles"]:
                for p in ("xx", "yy"):
                    if p in rec:
                        z = rec[p]
                        f.write(
                            TAB.join(
                                [
                                    result["uvfits"],
                                    str(rec["tile"]),
                                    rec["name"],
                                    p.upper(),
                                    "" if z is None else f"{z:.3f}",
                                    "" if rec[p + "_frac2"] is None else f"{rec[p + '_frac2']:.3f}",
                                    str(rec[p + "_nbl"]),
                                    "1" if rec["tile"] in result["comb_ants"] else "0",
                                ]
                            )
                            + NL
                        )
    print(json.dumps({k: v for k, v in result.items() if k != "tiles"}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
