"""
NavIC L1 Signal Interoperability Test (RTCM paper 2025-SC104-1429).

Encodes 2-hour (k + l sessions, 1 Hz) RINEX 4.02 observation data from two
receivers (Javad and Septentrio) into RTCM MSM3-MSM7 messages for GPS (L1C/A, L5),
Galileo (E1, E5a), and NavIC (L1, L5), then decodes and verifies acceptance
criterions 2.2.1 (observables correspondence) and 2.2.2 (GPS-NavIC time offset).
"""

import argparse
import glob
import os
import numpy as np

from cssrlib.gnss import rSigRnx, uGNSS, uTYP, rCST, sat2id, time2gpst, timediff
from cssrlib.rinex import rnxdec
from cssrlib.rtcm import rtcm, rtcme


def decode_msm_frame(frame: bytes, week: int, dec: rtcm = None):
    """Decode a single RTCM 3 MSM frame."""
    if dec is None:
        dec = rtcm()
    dec.week = week
    if not dec.sync(frame, 0):
        raise ValueError("RTCM sync failed")
    if not dec.checksum(frame, 0, len(frame)):
        raise ValueError("RTCM checksum failed")
    _, obs_dec, _, _, _ = dec.decode(frame[:dec.len + 3])
    return dec, obs_dec


def verify_roundtrip(obs_src, obs_dec, sys: uGNSS, msm: int, stats: dict):
    """Verify decoded MSM observations against source RINEX data (Criterion 2.2.1)."""
    if abs(timediff(obs_dec.time, obs_src.t)) >= 1e-3:
        stats["time_err"] += 1

    # Tolerance based on RTCM MSM quantization
    pr_tol = 0.02 if msm < 6 else 1e-3      # [m]
    cp_tol = 0.01 if msm < 6 else 1e-3      # [cycle]
    cn_tol = 1.0 if msm < 6 else 0.0625     # [dB-Hz]
    dp_tol = 0.01                           # [Hz]

    rms = rCST.CLIGHT * 1e-3
    pr_max_m = ((1 << (14 if msm < 6 else 19)) - 1) * (
        rCST.P2_24 if msm < 6 else rCST.P2_29) * rms
    cp_max_m = ((1 << (21 if msm < 6 else 23)) - 1) * (
        rCST.P2_29 if msm < 6 else rCST.P2_31) * rms

    src_sigs_c = obs_src.sig[sys][uTYP.C]
    dec_sigs_c = obs_dec.sig[sys][uTYP.C]

    for dec_row, sat in enumerate(obs_dec.sat):
        src_row = int(np.where(obs_src.sat == sat)[0][0])

        p_ref = 0.0
        for j in range(len(src_sigs_c)):
            if obs_src.P[src_row, j] != 0.0:
                p_ref = obs_src.P[src_row, j]
                break
        if p_ref > 0.0:
            if msm <= 3:
                r_approx = round(p_ref / rms) * rms
            else:
                r_approx = round(p_ref / (rms * rCST.P2_10)) * (rms * rCST.P2_10)
        else:
            r_approx = 0.0

        for dec_col, dsig in enumerate(dec_sigs_c):
            src_col = next(j for j, s in enumerate(src_sigs_c) if s.sig == dsig.sig)

            if msm != 2 and obs_src.P[src_row, src_col] != 0.0:
                if obs_dec.P[dec_row, dec_col] != 0.0:
                    diff_p = abs(obs_dec.P[dec_row, dec_col] - obs_src.P[src_row, src_col])
                    stats["max_dp"] = max(stats["max_dp"], diff_p)
                    if diff_p >= pr_tol:
                        stats["fail"] += 1
                    else:
                        stats["n_p"] += 1
                elif r_approx > 0.0 and abs(obs_src.P[src_row, src_col] - r_approx) <= pr_max_m:
                    stats["fail"] += 1

            if msm > 1 and obs_src.L[src_row, src_col] != 0.0:
                if obs_dec.L[dec_row, dec_col] != 0.0:
                    diff_l = abs(obs_dec.L[dec_row, dec_col] - obs_src.L[src_row, src_col])
                    stats["max_dl"] = max(stats["max_dl"], diff_l)
                    if diff_l >= cp_tol:
                        stats["fail"] += 1
                    else:
                        stats["n_l"] += 1
                else:
                    freq = dsig.frequency()
                    cp_diff = abs(obs_src.L[src_row, src_col] * rCST.CLIGHT / freq - r_approx)
                    if r_approx > 0.0 and cp_diff <= cp_max_m:
                        stats["fail"] += 1

            if msm > 3 and obs_src.S[src_row, src_col] != 0.0:
                diff_s = abs(obs_dec.S[dec_row, dec_col] - obs_src.S[src_row, src_col])
                stats["max_ds"] = max(stats["max_ds"], diff_s)
                if diff_s > cn_tol:
                    stats["fail"] += 1
                else:
                    stats["n_s"] += 1

            if msm in (5, 7) and obs_src.D[src_row, src_col] != 0.0:
                if obs_dec.D[dec_row, dec_col] != 0.0:
                    diff_d = abs(obs_dec.D[dec_row, dec_col] - obs_src.D[src_row, src_col])
                    stats["max_dd"] = max(stats["max_dd"], diff_d)
                    if diff_d >= dp_tol:
                        stats["fail"] += 1
                    else:
                        stats["n_d"] += 1
                else:
                    rr_vals = []
                    for j, s_c in enumerate(src_sigs_c):
                        if obs_src.D[src_row, j] != 0.0:
                            frq_j = s_c.frequency()
                            if frq_j:
                                rr_vals.append(-obs_src.D[src_row, j] * rCST.CLIGHT / frq_j)
                    rr_approx = round(0.5 * (min(rr_vals) + max(rr_vals))) if rr_vals else 0.0
                    rr_val = -obs_src.D[src_row, src_col] * rCST.CLIGHT / dsig.frequency()
                    if abs(rr_val - rr_approx) <= 1.6383:
                        stats["fail"] += 1


def main():
    parser = argparse.ArgumentParser(description="NavIC L1 Interoperability Test (SC104-1429)")
    parser.add_argument("--doy", default="doy2026-348",
                        help="Dataset folder under cssrlib-data/data/ [doy2026-348]")
    args = parser.parse_args()

    base_dir = os.path.dirname(os.path.abspath(__file__))
    data_dir = os.path.join(base_dir, "../../data", args.doy)
    out_dir = os.path.join(data_dir, "interop")

    sigs_jav = [
        rSigRnx("GC1C"), rSigRnx("GC5X"),
        rSigRnx("GL1C"), rSigRnx("GL5X"),
        rSigRnx("GD1C"), rSigRnx("GD5X"),
        rSigRnx("GS1C"), rSigRnx("GS5X"),
        rSigRnx("EC1X"), rSigRnx("EC5X"),
        rSigRnx("EL1X"), rSigRnx("EL5X"),
        rSigRnx("ED1X"), rSigRnx("ED5X"),
        rSigRnx("ES1X"), rSigRnx("ES5X"),
        rSigRnx("IC1X"), rSigRnx("IC5A"),
        rSigRnx("IL1X"), rSigRnx("IL5A"),
        rSigRnx("ID1X"), rSigRnx("ID5A"),
        rSigRnx("IS1X"), rSigRnx("IS5A"),
    ]
    sigs_sept = [
        rSigRnx("GC1C"), rSigRnx("GC5Q"),
        rSigRnx("GL1C"), rSigRnx("GL5Q"),
        rSigRnx("GD1C"), rSigRnx("GD5Q"),
        rSigRnx("GS1C"), rSigRnx("GS5Q"),
        rSigRnx("EC1C"), rSigRnx("EC5Q"),
        rSigRnx("EL1C"), rSigRnx("EL5Q"),
        rSigRnx("ED1C"), rSigRnx("ED5Q"),
        rSigRnx("ES1C"), rSigRnx("ES5Q"),
        rSigRnx("IC1P"), rSigRnx("IC5A"),
        rSigRnx("IL1P"), rSigRnx("IL5A"),
        rSigRnx("ID1P"), rSigRnx("ID5A"),
        rSigRnx("IS1P"), rSigRnx("IS5A"),
    ]

    jav_files = sorted(os.path.basename(p) for p in glob.glob(os.path.join(data_dir, "jav*[kl].obs")))
    sept_files = sorted(os.path.basename(p) for p in glob.glob(os.path.join(data_dir, "sept*[kl].obs")))
    if not jav_files and not sept_files:
        print(f"No observation files found in {data_dir}; skipping test.")
        return
    os.makedirs(out_dir, exist_ok=True)
    jav_tag = os.path.splitext(jav_files[0])[0][:-1] if jav_files else "jav"
    sept_tag = os.path.splitext(sept_files[0])[0][:-1] if sept_files else "sept"

    providers = [
        (jav_tag, jav_files, sigs_jav),
        (sept_tag, sept_files, sigs_sept),
    ]

    sys_bases = [
        (uGNSS.GPS, 1071),
        (uGNSS.GAL, 1091),
        (uGNSS.IRN, 1131),
    ]
    msm_variants = [3, 4, 5, 6, 7]

    enc = rtcme()
    dec_rtcm = rtcm()
    overall_pass = True

    for name, session_files, sigs in providers:
        print(f"=== Provider: {name} ({' + '.join(session_files)}) ===")
        rtcm_bufs = {m: bytearray() for m in msm_variants}
        stats = {
            m: {"n_p": 0, "n_l": 0, "n_s": 0, "n_d": 0,
                "max_dp": 0.0, "max_dl": 0.0, "max_ds": 0.0, "max_dd": 0.0,
                "time_err": 0, "fail": 0}
            for m in msm_variants
        }
        total_epochs = 0
        max_gps_irn_dt = 0.0
        gps_irn_checked = 0

        for fname in session_files:
            obsfile = os.path.join(data_dir, fname)
            rnx = rnxdec()
            rnx.setSignals(sigs)
            if rnx.decode_obsh(obsfile) < 0:
                raise FileNotFoundError(f"Failed to read header: {obsfile}")

            while True:
                obs = rnx.decode_obs()
                if obs is None or len(obs.sat) == 0:
                    break

                week, _ = time2gpst(obs.t)
                do_verify_all = (total_epochs < 10) or (total_epochs % 10 == 0)

                for msm_num in msm_variants:
                    t_sys = {}
                    for sys_idx, (sys, mt_base) in enumerate(sys_bases):
                        mt = mt_base + msm_num - 1
                        mi = (sys_idx < len(sys_bases) - 1)
                        frame = enc.encode_frame(obs, mt, mi=mi)
                        if not frame:
                            continue
                        rtcm_bufs[msm_num].extend(frame)

                        if msm_num == 7 or do_verify_all:
                            dec, obs_dec = decode_msm_frame(frame, week, dec_rtcm)
                            assert dec.msgtype == mt
                            verify_roundtrip(obs, obs_dec, sys, msm_num, stats[msm_num])
                            t_sys[sys] = obs_dec.time

                    if msm_num == 7 and uGNSS.GPS in t_sys and uGNSS.IRN in t_sys:
                        dt = abs(timediff(t_sys[uGNSS.GPS], t_sys[uGNSS.IRN]))
                        max_gps_irn_dt = max(max_gps_irn_dt, dt)
                        gps_irn_checked += 1

                total_epochs += 1

            rnx.fobs.close()

        for msm_num in msm_variants:
            out_path = os.path.join(out_dir, f"{name}_msm{msm_num}.rtcm3")
            with open(out_path, "wb") as fh:
                fh.write(rtcm_bufs[msm_num])
            st = stats[msm_num]
            ok_221 = (st["fail"] == 0 and st["time_err"] == 0)
            overall_pass = overall_pass and ok_221
            print(f"  MSM{msm_num} -> {os.path.basename(out_path)} "
                  f"({len(rtcm_bufs[msm_num]):,} B) | "
                  f"P:{st['n_p']}({st['max_dp']:.4f}m) "
                  f"L:{st['n_l']}({st['max_dl']:.5f}cyc) "
                  f"S:{st['n_s']}({st['max_ds']:.4f}dB) "
                  f"D:{st['n_d']}({st['max_dd']:.4f}Hz) | "
                  f"2.2.1={'yes' if ok_221 else 'no'}")

        ok_222 = (gps_irn_checked > 0 and max_gps_irn_dt < 1e-3)
        overall_pass = overall_pass and ok_222
        print(f"  Epochs={total_epochs} | Criterion 2.2.2 (GPS-NavIC dt max={max_gps_irn_dt*1e3:.3f} ms, "
              f"n={gps_irn_checked}): {'yes' if ok_222 else 'no'}")

    print(f"\nSC104-1429 Interoperability Test Result: {'yes' if overall_pass else 'no'}")
    assert overall_pass, "Interoperability test failed!"


if __name__ == "__main__":
    main()
