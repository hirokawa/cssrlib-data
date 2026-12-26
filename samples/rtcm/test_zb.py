"""
Zero-baseline interoperability test between Javad DELTA-3S and Septentrio PolaRx5
connected to the same antenna: JAVRINGANT_DM JVDM
Approx position XYZ: [-3962109.0858, 3381309.5419, 3668679.5562]
"""

import argparse
import glob
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from cssrlib.rinex import rnxdec, sync_obs
from cssrlib.gnss import rSigRnx, uGNSS, rCST, sat2prn, timediff, Nav, ecef2pos, ecef2enu
from cssrlib.rtk import rtkpos


def circular_frac_stats(dd_vals):
    """Compute fractional-cycle mean and std (wrapping around +/-0.5 cycle)."""
    arr = np.asarray(dd_vals, dtype=float)
    ang = 2.0 * np.pi * arr
    mean_ang = np.angle(np.mean(np.exp(1j * ang)))
    mean_cyc = mean_ang / (2.0 * np.pi)
    diff = (arr - mean_cyc + 0.5) % 1.0 - 0.5
    return mean_cyc, np.std(diff), np.sqrt(np.mean(diff ** 2))


def run_dd_analysis(data_dir, jav_files, sept_files, sigs_jav, sigs_sept):
    """Compute zero-baseline double-difference statistics over 2 hours."""
    pairs = [
        (uGNSS.GPS, 0, "GPS L1C/A (C1C vs C1C)", sigs_jav[0].wavelength()),
        (uGNSS.GPS, 1, "GPS L5    (C5X vs C5Q)", sigs_jav[1].wavelength()),
        (uGNSS.GAL, 0, "GAL E1    (C1X vs C1C)", sigs_jav[8].wavelength()),
        (uGNSS.GAL, 1, "GAL E5a   (C5X vs C5Q)", sigs_jav[9].wavelength()),
        (uGNSS.IRN, 0, "IRN L1    (C1X vs C1P)", sigs_jav[16].wavelength()),
        (uGNSS.IRN, 1, "IRN L5    (C5A vs C5A)", sigs_jav[17].wavelength()),
    ]

    dd_p = {k: [] for k in range(len(pairs))}
    dd_l = {k: [] for k in range(len(pairs))}
    dd_d = {k: [] for k in range(len(pairs))}
    dd_t = {k: [] for k in range(len(pairs))}
    sd_s = {k: [] for k in range(len(pairs))}

    total_epochs = 0
    t0 = None
    t_clk = []
    dt_rx_list = []

    for f_jav, f_sept in zip(jav_files, sept_files):
        dec_j = rnxdec()
        dec_s = rnxdec()
        dec_j.setSignals(sigs_jav)
        dec_s.setSignals(sigs_sept)
        dec_j.decode_obsh(f_jav)
        dec_s.decode_obsh(f_sept)

        while True:
            obs_j, obs_s = sync_obs(dec_j, dec_s)
            if obs_j is None or obs_s is None or len(obs_j.sat) == 0 or len(obs_s.sat) == 0:
                break

            if t0 is None:
                t0 = obs_j.t
            t_hr = timediff(obs_j.t, t0) / 3600.0

            map_j = {int(s): idx for idx, s in enumerate(obs_j.sat)}
            map_s = {int(s): idx for idx, s in enumerate(obs_s.sat)}
            common_sats = sorted(set(map_j.keys()) & set(map_s.keys()))

            # Estimate relative receiver clock offset dt_rx = (t_rx_jav - t_rx_sept) [s]
            sd_p_clk = []
            for s in common_sats:
                if sat2prn(s)[0] != uGNSS.GPS:
                    continue
                ij, i_s = map_j[s], map_s[s]
                pj, ps = obs_j.P[ij, 0], obs_s.P[i_s, 0]
                if pj != 0.0 and ps != 0.0:
                    sd_p_clk.append(pj - ps)
            dt_rx = np.median(sd_p_clk) / rCST.CLIGHT if sd_p_clk else 0.0
            t_clk.append(t_hr)
            dt_rx_list.append(dt_rx)

            for p_idx, (sys, col, _, lam) in enumerate(pairs):
                sys_sats = [s for s in common_sats if sat2prn(s)[0] == sys]
                if len(sys_sats) < 2:
                    continue

                sd_p_list, sd_l_list, sd_d_list = [], [], []
                for s in sys_sats:
                    ij, i_s = map_j[s], map_s[s]
                    pj, ps = obs_j.P[ij, col], obs_s.P[i_s, col]
                    lj, ls = obs_j.L[ij, col], obs_s.L[i_s, col]
                    dj, ds = obs_j.D[ij, col], obs_s.D[i_s, col]
                    sj, ss = obs_j.S[ij, col], obs_s.S[i_s, col]
                    if sj != 0.0 and ss != 0.0:
                        sd_s[p_idx].append(sj - ss)
                    if pj != 0.0 and ps != 0.0 and lj != 0.0 and ls != 0.0:
                        d_use = dj if dj != 0.0 else ds
                        sd_p_list.append((pj - ps) - d_use * lam * dt_rx)
                        sd_l_list.append((lj - ls) + d_use * dt_rx)
                        if dj != 0.0 and ds != 0.0:
                            sd_d_list.append(dj - ds)
                        else:
                            sd_d_list.append(np.nan)

                if len(sd_p_list) < 2:
                    continue

                for k in range(1, len(sd_p_list)):
                    dd_t[p_idx].append(t_hr)
                    dd_p[p_idx].append(sd_p_list[k] - sd_p_list[0])
                    dd_l[p_idx].append(sd_l_list[k] - sd_l_list[0])
                    if not np.isnan(sd_d_list[k]) and not np.isnan(sd_d_list[0]):
                        dd_d[p_idx].append(sd_d_list[k] - sd_d_list[0])

            total_epochs += 1

        dec_j.fobs.close()
        dec_s.fobs.close()

    dt_arr = np.array(dt_rx_list) * 1e6
    print(f"=== Zero-Baseline Double-Difference Summary ({total_epochs} synced epochs) ===")
    print(f"Relative rx clock (Javad - Septentrio): mean={np.mean(dt_arr):.2f} us, "
          f"min={np.min(dt_arr):.2f} us, max={np.max(dt_arr):.2f} us")
    print(f"{'Signal':<25} {'N_DD':>7} {'DD_P mean(std) [m]':>22} "
          f"{'DD_L_frac mean(std) [cyc]':>27} {'DD_L std [mm]':>14} {'SD_CN0 [dB]':>13}")
    for p_idx, (_, _, label, lam) in enumerate(pairs):
        if not dd_p[p_idx]:
            print(f"{label:<25} {'0':>7}")
            continue
        arr_p = np.array(dd_p[p_idx])
        med_p = np.median(arr_p)
        in_p = arr_p[np.abs(arr_p - med_p) < 50.0]
        mean_p, std_p = np.mean(in_p), np.std(in_p)

        mean_c, std_c, _ = circular_frac_stats(dd_l[p_idx])
        std_mm = std_c * lam * 1e3

        arr_s = np.array(sd_s[p_idx]) if sd_s[p_idx] else np.array([0.0])
        mean_s = np.mean(arr_s)

        print(f"{label:<25} {len(arr_p):>7d} {mean_p:>9.4f} ({std_p:>6.4f}) "
              f"{mean_c:>11.4f} ({std_c:>6.4f}) {std_mm:>13.2f} {mean_s:>13.2f}")

    # Plot zero-baseline DD results
    plot_path = os.path.join(data_dir, "zero_baseline_dd.png")
    fig = plt.figure(figsize=(13, 11), dpi=150)
    gs = fig.add_gridspec(4, 2, height_ratios=[0.85, 1.0, 1.0, 1.0], hspace=0.38, wspace=0.22)

    ax_clk = fig.add_subplot(gs[0, :])
    ax_clk.plot(t_clk, dt_arr, linewidth=0.6, color="#333333")
    ax_clk.set_title("Zero-Baseline Interoperability: Javad DELTA-3S vs Septentrio PolaRx5 (2 h)", fontsize=12)
    ax_clk.set_ylabel("Rel. Rx Clock [us]")
    ax_clk.set_xlim(0, 2.0)
    ax_clk.grid(True, alpha=0.3)

    constellation_groups = [
        ("GPS", [(0, "L1C/A (C1C/C1C)", "#1f77b4"), (1, "L5 (C5X/C5Q)", "#ff7f0e")]),
        ("Galileo", [(2, "E1 (C1X/C1C)", "#2ca02c"), (3, "E5a (C5X/C5Q)", "#d62728")]),
        ("NavIC", [(4, "L1 (C1X/C1P)", "#9467bd"), (5, "L5 (C5A/C5A)", "#8c564b")]),
    ]

    for r_idx, (cname, sigs_info) in enumerate(constellation_groups, start=1):
        ax_p = fig.add_subplot(gs[r_idx, 0], sharex=ax_clk)
        ax_l = fig.add_subplot(gs[r_idx, 1], sharex=ax_clk)

        for p_idx, slabel, color in sigs_info:
            if not dd_p[p_idx]:
                continue
            t_arr = np.array(dd_t[p_idx])
            arr_p = np.array(dd_p[p_idx])
            med_p = np.median(arr_p)
            mask_p = np.abs(arr_p - med_p) < 50.0
            ax_p.plot(t_arr[mask_p], arr_p[mask_p], ".", markersize=1.2, alpha=0.45,
                      color=color, label=slabel)

            arr_l = np.array(dd_l[p_idx])
            frac_l = (arr_l + 0.5) % 1.0 - 0.5
            ax_l.plot(t_arr, frac_l, ".", markersize=1.2, alpha=0.45,
                      color=color, label=slabel)

        ax_p.set_ylabel(f"{cname} Code DD [m]")
        ax_p.set_ylim(-3.0, 3.0)
        ax_p.grid(True, alpha=0.3)
        ax_p.legend(loc="upper right", markerscale=5, fontsize=8)

        ax_l.set_ylabel(f"{cname} Phase DD [cyc]")
        ax_l.set_ylim(-0.15, 0.15)
        ax_l.grid(True, alpha=0.3)
        ax_l.legend(loc="upper right", markerscale=5, fontsize=8)

        if r_idx == 3:
            ax_p.set_xlabel("Elapsed Time [h]")
            ax_l.set_xlabel("Elapsed Time [h]")

    fig.savefig(plot_path, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved DD plot: {plot_path}")


def run_zero_baseline_rtk(data_dir, nav_file, jav_obs, sept_obs, xyz_ref):
    """Run zero-baseline RTK (GPS+Galileo L1/L5) on first session."""
    nav = Nav()
    nav.rb = list(xyz_ref)
    pos_ref = ecef2pos(xyz_ref)

    sigs_j = [
        rSigRnx("GC1C"), rSigRnx("GC5X"), rSigRnx("GL1C"), rSigRnx("GL5X"), rSigRnx("GS1C"), rSigRnx("GS5X"),
        rSigRnx("EC1X"), rSigRnx("EC5X"), rSigRnx("EL1X"), rSigRnx("EL5X"), rSigRnx("ES1X"), rSigRnx("ES5X"),
    ]
    sigs_s = [
        rSigRnx("GC1C"), rSigRnx("GC5Q"), rSigRnx("GL1C"), rSigRnx("GL5Q"), rSigRnx("GS1C"), rSigRnx("GS5Q"),
        rSigRnx("EC1C"), rSigRnx("EC5Q"), rSigRnx("EL1C"), rSigRnx("EL5Q"), rSigRnx("ES1C"), rSigRnx("ES5Q"),
    ]

    dec_j = rnxdec()
    dec_s = rnxdec()
    dec_j.setSignals(sigs_j)
    dec_s.setSignals(sigs_s)

    dec_j.decode_nav(nav_file, nav)
    dec_j.decode_obsh(jav_obs)
    dec_s.decode_obsh(sept_obs)

    rtk = rtkpos(nav, xyz_ref, os.path.join(data_dir, "test_zb_rtk.log"))
    nep = 600
    enu = np.full((nep, 3), np.nan)
    smode = np.zeros(nep, dtype=int)

    k = 0
    while k < nep:
        obs_j, obs_s = sync_obs(dec_j, dec_s)
        if obs_j is None or obs_s is None or len(obs_j.sat) == 0 or len(obs_s.sat) == 0:
            break
        if k == 0:
            nav.t = obs_j.t
        rtk.process(obs_j, obsb=obs_s)
        smode[k] = nav.smode
        sol = nav.xa[0:3] if nav.smode == 4 else nav.x[0:3]
        enu[k, :] = ecef2enu(pos_ref, sol - xyz_ref)
        k += 1

    dec_j.fobs.close()
    dec_s.fobs.close()

    fix = smode[:k] == 4
    print(f"\n=== Zero-Baseline RTK (GPS+GAL L1/L5, {k} epochs) ===")
    print(f"  Fix rate: {np.sum(fix)}/{k} ({100.0*np.sum(fix)/max(k,1):.1f}%)")
    if np.any(fix):
        enu_fix = enu[:k][fix]
        print(f"  ENU mean (fix): E={np.mean(enu_fix[:,0])*1e3:.2f} mm, "
              f"N={np.mean(enu_fix[:,1])*1e3:.2f} mm, U={np.mean(enu_fix[:,2])*1e3:.2f} mm")
        print(f"  ENU std  (fix): E={np.std(enu_fix[:,0])*1e3:.2f} mm, "
              f"N={np.std(enu_fix[:,1])*1e3:.2f} mm, U={np.std(enu_fix[:,2])*1e3:.2f} mm")


def main():
    parser = argparse.ArgumentParser(description="Zero-Baseline Test")
    parser.add_argument("--doy", default="doy2026-348",
                        help="Dataset folder under cssrlib-data/data/ [doy2026-348]")
    args = parser.parse_args()

    base_dir = os.path.dirname(os.path.abspath(__file__))
    data_dir = os.path.join(base_dir, "../data", args.doy)
    xyz_ref = np.array([-3962109.0858, 3381309.5419, 3668679.5562])

    jav_files = sorted(glob.glob(os.path.join(data_dir, "jav*[kl].obs")))
    sept_files = sorted(glob.glob(os.path.join(data_dir, "sept*[kl].obs")))
    nav_files = sorted(glob.glob(os.path.join(data_dir, "sept*k.nav")))

    sigs_jav = [
        rSigRnx("GC1C"), rSigRnx("GC5X"), rSigRnx("GL1C"), rSigRnx("GL5X"),
        rSigRnx("GD1C"), rSigRnx("GD5X"), rSigRnx("GS1C"), rSigRnx("GS5X"),
        rSigRnx("EC1X"), rSigRnx("EC5X"), rSigRnx("EL1X"), rSigRnx("EL5X"),
        rSigRnx("ED1X"), rSigRnx("ED5X"), rSigRnx("ES1X"), rSigRnx("ES5X"),
        rSigRnx("IC1X"), rSigRnx("IC5A"), rSigRnx("IL1X"), rSigRnx("IL5A"),
        rSigRnx("ID1X"), rSigRnx("ID5A"), rSigRnx("IS1X"), rSigRnx("IS5A"),
    ]
    sigs_sept = [
        rSigRnx("GC1C"), rSigRnx("GC5Q"), rSigRnx("GL1C"), rSigRnx("GL5Q"),
        rSigRnx("GD1C"), rSigRnx("GD5Q"), rSigRnx("GS1C"), rSigRnx("GS5Q"),
        rSigRnx("EC1C"), rSigRnx("EC5Q"), rSigRnx("EL1C"), rSigRnx("EL5Q"),
        rSigRnx("ED1C"), rSigRnx("ED5Q"), rSigRnx("ES1C"), rSigRnx("ES5Q"),
        rSigRnx("IC1P"), rSigRnx("IC5A"), rSigRnx("IL1P"), rSigRnx("IL5A"),
        rSigRnx("ID1P"), rSigRnx("ID5A"), rSigRnx("IS1P"), rSigRnx("IS5A"),
    ]

    run_dd_analysis(data_dir, jav_files, sept_files, sigs_jav, sigs_sept)
    if nav_files and jav_files and sept_files:
        run_zero_baseline_rtk(data_dir, nav_files[0], jav_files[0], sept_files[0], xyz_ref)


if __name__ == "__main__":
    main()
