"""
Round-trip test for RTCM SSR Draft v0.9.x encoder/decoder in cssrlib.rtcm:
  - E60: SSR Metadata Message
  - E61: SSR Grid Definition Message (Grid Type 0, 1, 2)
  - E41/E64: GLONASS / QZSS SSR Orbit Correction (6-bit Satellite ID)
  - E80: SSR GNSS Satellite Antenna Message
  - E85/E90: SSR Satellite Phase Bias & Extended Phase Bias Property Message
  - E95: SSR Tropospheric Correction Message
  - E96: SSR Regional Ionospheric Correction Message
"""

import numpy as np

from cssrlib.cssrlib import local_corr
from cssrlib.gnss import gpst2time, prn2sat, uGNSS
from cssrlib.rtcm import rtcm, rtcme, satAntCorr


def roundtrip(enc: rtcme, mt: int, dec_setup=None) -> rtcm:
    """Encode an RTCM SSR frame and decode it back with CRC verification."""
    frame = enc.encode_frame(msgtype=mt)
    assert len(frame) > 6, f"Empty frame for MT{mt}"

    dec = rtcm()
    dec.week = 2449
    dec.time = gpst2time(2449, 0)
    if dec_setup is not None:
        dec_setup(dec)

    assert dec.sync(frame, 0), f"RTCM sync failed for MT{mt}"
    assert dec.checksum(frame, 0, len(frame)), f"RTCM checksum failed for MT{mt}"
    dec.decode(frame[:dec.len + 3])
    return dec


def test_e60_metadata():
    enc = rtcme()
    enc.iodssr, enc.pid, enc.sid = 3, 123, 2
    enc.ssr_meta = [
        {"mt": 1, "ap": True, "mi": False, "iodmi": True, "iodm": 5},
        {"mt": 7, "ap": True, "mi": True, "mci": 2, "iodmi": False,
         "mpi": True, "nb": 4, "data": 9, "gnss": 0, "be": 1},
    ]
    dec = roundtrip(enc, 60)
    assert dec.nm == 2
    assert dec.ssr_meta[0]["mt"] == 1 and dec.ssr_meta[0]["iodm"] == 5
    assert dec.ssr_meta[1]["mt"] == 7 and dec.ssr_meta[1]["be"] == 1
    print("E60 Metadata: OK")


def test_e61_grid():
    dtype0 = [("nid", "i4"), ("gid", "i4"), ("lat", "f8"), ("lon", "f8"), ("alt", "f8")]
    for gtype in (0, 1):
        enc = rtcme()
        enc.pid, enc.mi, enc.mmsn, enc.gid, enc.gtype = 10, False, 1, 5, gtype
        enc.grid = np.array(
            [(5, 0, 35.0, 139.0, 100.0), (5, 1, 35.5, 139.5, 150.0)], dtype=dtype0
        )
        dec = roundtrip(enc, 61)
        assert dec.mmsn == 1 and len(dec.grid) == 2
        assert abs(dec.grid[1]["lat"] - 35.5) < 1e-3

    # Grid type 2
    enc = rtcme()
    enc.pid, enc.mi, enc.mmsn, enc.gid, enc.gtype = 10, False, 2, 6, 2
    enc.nrow, enc.ncol, enc.dlat, enc.dlon, enc.gma = 2, 2, 0.5, 0.5, False
    enc.grid = np.array([(6, 0, 35.0, 139.0, 0.0)], dtype=dtype0)
    dec = roundtrip(enc, 61)
    assert dec.mmsn == 2 and len(dec.grid) == 4
    print("E61 Grid (types 0, 1, 2): OK")


def test_e41_e64_orbit():
    for mt, sys_id, prn in [(41, uGNSS.GLO, 25), (64, uGNSS.QZS, 201)]:
        enc = rtcme()
        lc = local_corr()
        lc.iode, lc.dorb, lc.ddorb = {}, {}, {}
        enc.lc = {0: lc}
        enc.datum = 0
        enc.tow = 1000
        sat = prn2sat(sys_id, prn)
        enc.sat_n = [sat]
        lc.iode[sat] = 12
        lc.dorb[sat] = np.array([0.1, -0.2, 0.3])
        lc.ddorb[sat] = np.array([0.0, 0.0, 0.0])

        dec = roundtrip(enc, mt)
        assert sat in dec.lc[0].dorb
        assert abs(dec.lc[0].dorb[sat][0] - 0.1) < 1e-3
    print("E41 GLO & E64 QZS Orbit (6-bit sat ID): OK")


def test_e80_satant():
    enc = rtcme()
    enc.antc = {}
    enc.pid, enc.iods, enc.emax, enc.nde = 100, 3, 2, 5
    sat = prn2sat(uGNSS.GPS, 1)
    enc.antc[sat] = {1: satAntCorr(0.123, np.array([0.001, 0.002, -0.003]))}

    dec = roundtrip(enc, 80)
    assert abs(dec.antc[sat][1].nadc - 0.123) < 1e-3
    assert abs(dec.antc[sat][1].naddc[2] - (-0.003)) < 1e-3
    print("E80 Satellite Antenna: OK")


def test_e90_pbias_ex():
    sat = prn2sat(uGNSS.GPS, 1)
    enc = rtcme()
    lc = local_corr()
    lc.pbias = {sat: {"L1C": 0.12, "L2W": -0.34}}
    lc.wl = {sat: {"L1C": 2, "L2W": 1}}
    enc.lc = {0: lc}
    enc.inet = 0
    enc.tow = 1000
    enc.iexpb = 5

    def setup(d):
        d.iexpb = 5
        d.lc[0].pbias = {sat: {"L1C": 0.12, "L2W": -0.34}}

    dec = roundtrip(enc, 90, setup)
    assert dec.lc[0].wl[sat]["L1C"] == 2 and dec.lc[0].wl[sat]["L2W"] == 1
    print("E90 Extended Phase Bias: OK")


def test_e95_trop():
    enc = rtcme()
    lc = local_corr()
    enc.lc = {5: lc}
    enc.tow, enc.gid, enc.mmi, enc.nlen, enc.mlen = 1000, 5, True, 8, 10
    lc.ofst, lc.ng = 0, 2
    lc.maph = np.array([0.0012, 0.0030, 0.068])
    lc.mapw = np.array([0.0005, 0.0016, 0.048])
    lc.ct = np.array([[2.31, 0.001, -0.002, 0.0], [0.26, 0.0005, -0.0005, 0.0]])
    lc.dth = np.array([0.002, -0.003])
    lc.dtw = np.array([0.010, -0.015])

    def setup(d):
        d.lc[5] = local_corr()
        d.lc[5].ng = 2

    dec = roundtrip(enc, 95, setup)
    assert abs(dec.lc[5].dth[1] - (-0.003)) < 2e-4
    assert abs(dec.lc[5].dtw[0] - 0.010) < 2e-4
    print("E95 Troposphere: OK")


def test_e96_iono():
    enc = rtcme()
    lc = local_corr()
    lc.ci, lc.stype, lc.dstec = {}, {}, {}
    enc.lc = {5: lc}
    enc.tow, enc.gid, enc.mmi, enc.rlen, enc.scl_iono = 1000, 5, True, 12, 2e-3
    sat = prn2sat(uGNSS.GPS, 5)
    lc.flg_stec = 3
    lc.ofst, lc.ng = 0, 2
    lc.ci[sat] = np.array([12.34, 0.1, -0.2])
    lc.stype[sat] = 1
    lc.dstec[sat] = np.array([0.5, -0.25])

    def setup(d):
        d.lc[5] = local_corr()
        d.lc[5].ng = 2

    dec = roundtrip(enc, 96, setup)
    assert abs(dec.lc[5].ci[sat][0] - 12.34) < 0.02
    assert abs(dec.lc[5].dstec[sat][1] - (-0.25)) < 0.005
    print("E96 Regional Ionosphere: OK")


def main():
    test_e60_metadata()
    test_e61_grid()
    test_e41_e64_orbit()
    test_e80_satant()
    test_e90_pbias_ex()
    test_e95_trop()
    test_e96_iono()
    print("All RTCM SSR v0.9.x round-trip tests passed.")


if __name__ == "__main__":
    main()
