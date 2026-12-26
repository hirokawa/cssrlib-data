"""
Compare data transmission efficiency between BINEX (0x7f-05) and RTCM3 MSM (MSM4-MSM7)
using 3 hours (3072299A/B/C, 1 Hz) of Topcon NET-G5 observations (G, R, E, J).
"""

import os
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

base_dir = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(base_dir, "..", "receiver"))

from cssrlib.gnss import rSigRnx, uGNSS, uTYP
from cssrlib.rinex import rnxdec
from cssrlib.rtcm import rtcme
from decode_bnx import scan_bnx_frames


def get_bnx_stats(bnx_path: str):
    """Return total bytes, 0x7f-05 framed bytes, and 0x7f-05 epoch count."""
    with open(bnx_path, "rb") as fh:
        msg = fh.read()
    frames = scan_bnx_frames(msg, skip_crc=True)
    obs_bytes = 0
    obs_epochs = 0
    for rec_id, p, rlen, _ in frames:
        if rec_id == 0x7F and rlen > 0 and msg[p] == 0x05:
            # 1B sync + ubnxi(rec_id) + ubnxi(rec_len) + payload + CRC
            body_len = 1 + (1 if rlen < 128 else 2) + rlen
            crc_len = 1 if body_len < 128 else (2 if body_len < 4096 else 4)
            obs_bytes += 1 + body_len + crc_len
            obs_epochs += 1
    return len(msg), obs_bytes, obs_epochs


def encode_obs_rtcm(obs_path: str, msm_variants=(4, 5, 6, 7)):
    """Encode a RINEX 4.02 obs file (G, R, E, J) into RTCM3 MSM4-7 and collect byte counts."""
    sys_configs = [
        (uGNSS.GPS, 1071, ["GC1C", "GC1W", "GC2X", "GC2W", "GC5X"]),
        (uGNSS.GLO, 1081, ["RC1C", "RC1P", "RC2C", "RC2P"]),
        (uGNSS.GAL, 1091, ["EC1X", "EC5X", "EC7X", "EC8X"]),
        (uGNSS.QZS, 1111, ["JC1C", "JC2L", "JC5X"]),
    ]

    enc = rtcme()
    rtcm_bytes = {m: 0 for m in msm_variants}
    per_epoch_bytes = {m: None for m in msm_variants}
    total_cells = 0

    for sys_idx, (sys_id, mt_base, c_sigs) in enumerate(sys_configs):
        sigs = []
        for s in c_sigs:
            b = s[0] + s[2:]  # e.g. 'G1C'
            sigs.extend([
                rSigRnx(f"{b[0]}C{b[1:]}"),
                rSigRnx(f"{b[0]}L{b[1:]}"),
                rSigRnx(f"{b[0]}D{b[1:]}"),
                rSigRnx(f"{b[0]}S{b[1:]}"),
            ])

        rnx = rnxdec()
        rnx.setSignals(sigs)
        rnx.decode_obsh(obs_path)

        mi = (sys_idx < len(sys_configs) - 1)
        ep_list = {m: [] for m in msm_variants}

        while True:
            obs = rnx.decode_obs()
            if obs is None or len(obs.sat) == 0:
                break

            if sys_idx == 0:
                pass
            # Count valid cells for this constellation
            n_cells_ep = int(np.sum((obs.P != 0.0) | (obs.L != 0.0) | (obs.S != 0.0) | (obs.D != 0.0)))
            total_cells += n_cells_ep

            for m in msm_variants:
                mt = mt_base + m - 1
                frame = enc.encode_frame(obs, mt, mi=mi)
                n_b = len(frame)
                rtcm_bytes[m] += n_b
                ep_list[m].append(n_b)

        rnx.fobs.close()

        for m in msm_variants:
            arr = np.array(ep_list[m], dtype=int)
            if per_epoch_bytes[m] is None:
                per_epoch_bytes[m] = arr
            else:
                per_epoch_bytes[m] = per_epoch_bytes[m] + arr

    return rtcm_bytes, per_epoch_bytes, total_cells


def main():
    data_dir = os.path.join(base_dir, "..", "data", "doy2026-299")
    sessions = ["3072299A", "3072299B", "3072299C"]
    msm_variants = (4, 5, 6, 7)

    tot_bnx_all = 0
    tot_bnx_obs = 0
    tot_epochs = 0
    tot_cells = 0
    tot_rtcm = {m: 0 for m in msm_variants}

    bnx_ep_sizes = []
    rtcm7_ep_sizes = []

    print(f"{'Session':<10} {'Epochs':>6} {'BNX_0x7f05 [B]':>15} "
          f"{'MSM4 [B]':>12} {'MSM5 [B]':>12} {'MSM6 [B]':>12} {'MSM7 [B]':>12}")

    for ses in sessions:
        bnx_path = os.path.join(data_dir, f"{ses}.bnx")
        obs_path = os.path.join(data_dir, f"{ses}.obs")

        b_all, b_obs, n_ep = get_bnx_stats(bnx_path)
        r_bytes, r_ep, n_cells = encode_obs_rtcm(obs_path, msm_variants)

        tot_bnx_all += b_all
        tot_bnx_obs += b_obs
        tot_epochs += n_ep
        tot_cells += n_cells
        for m in msm_variants:
            tot_rtcm[m] += r_bytes[m]

        # Record per-epoch BINEX 0x7f-05 sizes for plotting
        with open(bnx_path, "rb") as fh:
            msg = fh.read()
        for rec_id, p, rlen, _ in scan_bnx_frames(msg, skip_crc=True):
            if rec_id == 0x7F and rlen > 0 and msg[p] == 0x05:
                body_len = 1 + (1 if rlen < 128 else 2) + rlen
                crc_len = 1 if body_len < 128 else (2 if body_len < 4096 else 4)
                bnx_ep_sizes.append(1 + body_len + crc_len)
        rtcm7_ep_sizes.extend(r_ep[7].tolist())

        print(f"{ses:<10} {n_ep:>6d} {b_obs:>15,d} "
              f"{r_bytes[4]:>12,d} {r_bytes[5]:>12,d} {r_bytes[6]:>12,d} {r_bytes[7]:>12,d}")

    print("-" * 82)
    print(f"{'TOTAL':<10} {tot_epochs:>6d} {tot_bnx_obs:>15,d} "
          f"{tot_rtcm[4]:>12,d} {tot_rtcm[5]:>12,d} {tot_rtcm[6]:>12,d} {tot_rtcm[7]:>12,d}")

    print(f"\n=== Efficiency Summary ({tot_epochs} epochs = 3 h @ 1 Hz, {tot_cells:,d} sat-sig cells) ===")
    print(f"Total .bnx file (obs+nav+meta): {tot_bnx_all:,d} B ({tot_bnx_all*8/tot_epochs/1e3:.2f} kbps)")
    rows = [
        ("BINEX 0x7f-05 (P,L,D,S)", tot_bnx_obs, 1.0),
        ("RTCM3 MSM4    (P,L,S)", tot_rtcm[4], tot_rtcm[4] / tot_bnx_obs),
        ("RTCM3 MSM5    (P,L,D,S)", tot_rtcm[5], tot_rtcm[5] / tot_bnx_obs),
        ("RTCM3 MSM6    (P,L,S hi-res)", tot_rtcm[6], tot_rtcm[6] / tot_bnx_obs),
        ("RTCM3 MSM7    (P,L,D,S hi-res)", tot_rtcm[7], tot_rtcm[7] / tot_bnx_obs),
    ]
    print(f"{'Format':<32} {'Bytes/epoch':>12} {'Bitrate [kbps]':>15} {'Bytes/cell':>12} {'vs BINEX':>10}")
    for label, nbytes, ratio in rows:
        b_ep = nbytes / tot_epochs
        kbps = nbytes * 8.0 / tot_epochs / 1e3
        b_cell = nbytes / tot_cells
        print(f"{label:<32} {b_ep:>12.1f} {kbps:>15.2f} {b_cell:>12.2f} {ratio:>9.3f}x")

    # Plot comparison
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.5), dpi=150)

    labels = ["BINEX\n0x7f-05", "RTCM3\nMSM4", "RTCM3\nMSM5", "RTCM3\nMSM6", "RTCM3\nMSM7"]
    kbps_vals = [nbytes * 8.0 / tot_epochs / 1e3 for _, nbytes, _ in rows]
    colors = ["#2ca02c", "#1f77b4", "#ff7f0e", "#9467bd", "#d62728"]
    bars = ax1.bar(labels, kbps_vals, color=colors, width=0.6)
    ax1.set_ylabel("Average Bitrate [kbps] (1 Hz)")
    ax1.set_title("BINEX 0x7f-05 vs RTCM3 MSM Bitrate (G+R+E+J)")
    ax1.grid(True, axis="y", alpha=0.3)
    for bar, val in zip(bars, kbps_vals):
        ax1.text(bar.get_x() + bar.get_width() / 2, val + 0.15, f"{val:.2f}",
                 ha="center", va="bottom", fontsize=8)
    ax1.set_ylim(0, max(kbps_vals) * 1.18)

    t_hr = np.arange(len(bnx_ep_sizes)) / 3600.0
    ax2.plot(t_hr, bnx_ep_sizes, linewidth=0.7, color="#2ca02c", label="BINEX 0x7f-05 (P,L,D,S)")
    ax2.plot(t_hr, rtcm7_ep_sizes, linewidth=0.7, color="#d62728", alpha=0.85, label="RTCM3 MSM7 (P,L,D,S)")
    ax2.set_xlabel("Elapsed Time [h]")
    ax2.set_ylabel("Frame Size per Epoch [bytes]")
    ax2.set_title("Per-Epoch Frame Size Over 3 Hours (3072299A/B/C)")
    ax2.set_xlim(0, 3.0)
    ax2.grid(True, alpha=0.3)
    ax2.legend(loc="upper right", fontsize=8)

    fig.tight_layout()
    plot_path = os.path.join(data_dir, "cmp_bnx_rtcm.png")
    fig.savefig(plot_path, bbox_inches="tight")
    plt.close(fig)
    print(f"\nSaved comparison plot: {plot_path}")


if __name__ == "__main__":
    main()
