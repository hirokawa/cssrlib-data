#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
BINEX (Binary Exchange Format) messages decoder.

Supports BINEX Record 0x00 (site/receiver metadata), Record 0x01 (GLONASS FCN),
and Record 0x7f Subrecord 0x05 (GNSS observables -> RINEX observation file).
"""

import argparse
from glob import glob
import multiprocessing as mp
import os
from pathlib import Path
import struct as st
import zlib

import numpy as np

from cssrlib.gnss import (
    Obs, gpst2time, prn2sat, rSigRnx, uGNSS, uSIG, uTYP,
)
from cssrlib.rawnav import rcvDec, rcvOpt


# BINEX 0x7f-05 constellation ID -> uGNSS
_BNX_SYS_MAP = {
    0: uGNSS.GPS,
    1: uGNSS.GLO,
    2: uGNSS.SBS,
    3: uGNSS.GAL,
    4: uGNSS.BDS,
    5: uGNSS.QZS,
    6: uGNSS.IRN,
}

# BINEX 0x7f-05 signal ID (sig_hdr & 0x3f) -> uSIG per constellation
_BNX_SIG_MAP = {
    uGNSS.GPS: {
        1: uSIG.L1C,
        3: uSIG.L1W,
        15: uSIG.L2X,
        17: uSIG.L2W,
        26: uSIG.L5X,
    },
    uGNSS.GLO: {
        1: uSIG.L1C,
        2: uSIG.L1P,
        11: uSIG.L2C,
        12: uSIG.L2P,
    },
    uGNSS.GAL: {
        4: uSIG.L1X,
        9: uSIG.L5X,
        13: uSIG.L7X,
        17: uSIG.L8X,
    },
    uGNSS.BDS: {
        1: uSIG.L2I,
        4: uSIG.L7I,
        7: uSIG.L6I,
    },
    uGNSS.QZS: {
        1: uSIG.L1C,
        10: uSIG.L2L,
        16: uSIG.L5X,
    },
    uGNSS.SBS: {
        1: uSIG.L1C,
        2: uSIG.L5X,
    },
    uGNSS.IRN: {
        1: uSIG.L5A,
        2: uSIG.L9A,
        3: uSIG.L1X,
    },
}


def _crc16_ccitt(buf: bytes) -> int:
    """Compute CRC-16-CCITT (poly 0x1021, init 0x0000) used by BINEX."""
    crc = 0
    for b in buf:
        crc ^= b << 8
        for _ in range(8):
            if crc & 0x8000:
                crc = ((crc << 1) ^ 0x1021) & 0xFFFF
            else:
                crc = (crc << 1) & 0xFFFF
    return crc


def _read_ubnxi(buf: bytes, pos: int, big_endian: bool = True):
    """Decode BINEX unsigned variable-length integer (1-4 bytes)."""
    val = 0
    if big_endian:
        for _ in range(4):
            b = buf[pos]
            pos += 1
            val = (val << 7) | (b & 0x7F)
            if not (b & 0x80):
                break
    else:
        shift = 0
        for _ in range(4):
            b = buf[pos]
            pos += 1
            val |= (b & 0x7F) << shift
            shift += 7
            if not (b & 0x80):
                break
    return val, pos


def scan_bnx_frames(msg: bytes, skip_crc: bool = False):
    """Scan BINEX stream and return list of (rec_id, payload_start, payload_len, big_endian)."""
    n = len(msg)
    pos = 0
    frames = []

    while pos < n - 4:
        sync = msg[pos]
        if sync not in (0xE2, 0xC2):
            pos += 1
            continue

        be = (sync == 0xE2)
        hdr_start = pos + 1
        try:
            rec_id, p = _read_ubnxi(msg, hdr_start, be)
            rec_len, p = _read_ubnxi(msg, p, be)
        except IndexError:
            break

        body_len = (p - hdr_start) + rec_len
        if body_len < 128:
            crc_len = 1
        elif body_len < 4096:
            crc_len = 2
        elif body_len < 1048576:
            crc_len = 4
        else:
            crc_len = 16

        crc_pos = p + rec_len
        if crc_pos + crc_len > n:
            pos += 1
            continue

        if not skip_crc:
            body = msg[hdr_start:crc_pos]
            if crc_len == 1:
                cs = 0
                for b in body:
                    cs ^= b
                ok = (cs == msg[crc_pos])
            elif crc_len == 2:
                cs = _crc16_ccitt(body)
                expected = st.unpack_from('>H' if be else '<H', msg, crc_pos)[0]
                ok = (cs == expected)
            elif crc_len == 4:
                cs = zlib.crc32(body) & 0xFFFFFFFF
                expected = st.unpack_from('>I' if be else '<I', msg, crc_pos)[0]
                ok = (cs == expected)
            else:
                ok = True
            if not ok:
                pos += 1
                continue

        frames.append((rec_id, p, rec_len, be))
        pos = crc_pos + crc_len

    return frames


class bnxDec(rcvDec):
    """Class for BINEX format decoder."""

    def __init__(self, opt=None, prefix='', gnss_t='GRECIJ'):
        super().__init__(opt, prefix, gnss_t)
        self.glo_fcn = {}
        self.seen_sigs = {}
        self.sig_col = {}
        self.nsig_max = 0
        self._freq_cache = {}
        self.nepoch = 0

    def parse_rec_00(self, payload: bytes, be: bool):
        """Parse BINEX Record 0x00 (site/receiver metadata)."""
        if len(payload) < 5 or not hasattr(self, 're'):
            return
        pos = 4  # skip uint4 minutes
        end = len(payload)
        while pos < end:
            fid, pos = _read_ubnxi(payload, pos, be)
            if fid == 0x00:
                if pos >= end:
                    break
                slen, pos = _read_ubnxi(payload, pos, be)
                text = payload[pos:pos + slen].decode('ascii', errors='replace')
                pos += slen
                if not self.re.rectype or self.re.rectype == 'unknown':
                    self.re.rectype = text
            elif fid in (0x01, 0x02, 0x03, 0x04, 0x0F, 0x11, 0x12, 0x1A, 0x1B):
                if pos >= end:
                    break
                slen, pos = _read_ubnxi(payload, pos, be)
                text = payload[pos:pos + slen].decode('ascii', errors='replace')
                pos += slen
                if fid == 0x0F:
                    self.re.marker = text
                elif fid == 0x1A:
                    self.re.rec = text
                elif fid == 0x1B:
                    self.re.recver = text
            elif fid == 0x1F:
                pos += 24  # 3x float8 XYZ approx position
            elif fid == 0x7F:
                if pos >= end:
                    break
                slen, pos = _read_ubnxi(payload, pos, be)
                pos += slen
            else:
                break

    def parse_rec_01_glo_fcn(self, payload: bytes):
        """Extract GLONASS FCN from BINEX Record 0x01 Subrecord 0x02."""
        if len(payload) >= 10 and payload[0] == 0x02:
            svid = payload[1]
            fcn = st.unpack_from('b', payload, 9)[0]
            if -7 <= fcn <= 6:
                self.glo_fcn[svid] = fcn

    def scan_rec_7f05(self, payload: bytes):
        """Pre-scan Record 0x7f-05 to discover active constellations and signals."""
        if len(payload) < 8 or payload[0] != 0x05:
            return
        ppos = 11 if (payload[7] & 0x80) else 8
        nsat = (payload[7] & 0x3F) + 1
        for _ in range(nsat):
            if ppos + 2 > len(payload):
                break
            b1 = payload[ppos + 1]
            nobs = b1 >> 4
            sys_id = b1 & 0x0F
            ppos += 2
            sys = _BNX_SYS_MAP.get(sys_id)
            for j in range(nobs):
                if ppos + 2 > len(payload):
                    break
                sh = payload[ppos]
                ppos += 1
                fl = payload[ppos]
                extra = 0
                if fl & 0x80:
                    extra += 1
                if fl & 0x40:
                    extra += 1
                if not (fl & 0x04):
                    extra -= 3
                ppos += (13 if j == 0 else 10) + extra
                if sys is not None and sys in self.sig_tab:
                    usig = _BNX_SIG_MAP.get(sys, {}).get(sh & 0x3F)
                    if usig is not None:
                        self.seen_sigs.setdefault(sys, set()).add(usig)

    def finalize_scan(self):
        """Configure RINEX encoder signal table from pre-scan results."""
        for sys in list(self.sig_tab.keys()):
            seen = self.seen_sigs.get(sys)
            if not seen:
                self.sig_tab[sys][uTYP.C] = []
                self.sig_tab[sys][uTYP.L] = []
                self.sig_tab[sys][uTYP.D] = []
                self.sig_tab[sys][uTYP.S] = []
                continue
            sig_order = list(_BNX_SIG_MAP.get(sys, {}).values())
            ordered = [s for s in sig_order if s in seen]
            for s in sorted(seen, key=int):
                if s not in ordered:
                    ordered.append(s)
            self.sig_tab[sys][uTYP.C] = [rSigRnx(sys, uTYP.C, s) for s in ordered]
            self.sig_tab[sys][uTYP.L] = [rSigRnx(sys, uTYP.L, s) for s in ordered]
            self.sig_tab[sys][uTYP.D] = [rSigRnx(sys, uTYP.D, s) for s in ordered]
            self.sig_tab[sys][uTYP.S] = [rSigRnx(sys, uTYP.S, s) for s in ordered]

        if hasattr(self, 're'):
            self.re.sig_tab = self.sig_tab

        self.nsig_max = max(
            (len(self.sig_tab[s][uTYP.C]) for s in self.sig_tab), default=0)
        self.nsig[uTYP.C] = self.nsig_max
        self.nsig[uTYP.L] = self.nsig_max
        self.nsig[uTYP.D] = self.nsig_max
        self.nsig[uTYP.S] = self.nsig_max

        self.sig_col = {}
        for sys, d_sys in self.sig_tab.items():
            for idx, rsig in enumerate(d_sys[uTYP.C]):
                self.sig_col[(sys, rsig.sig)] = idx

    def decode_rec_7f05(self, payload: bytes):
        """Decode BINEX Record 0x7f Subrecord 0x05 into Obs and write to RINEX."""
        if len(payload) < 8 or payload[0] != 0x05:
            return None

        mins, msec = st.unpack_from('>IH', payload, 1)
        week = mins // 10080
        tow = (mins % 10080) * 60.0 + msec * 1e-3
        time = gpst2time(week, tow)

        ppos = 11 if (payload[7] & 0x80) else 8
        nsat = (payload[7] & 0x3F) + 1

        sats = []
        rows_P, rows_L, rows_D, rows_S, rows_lli = [], [], [], [], []
        nsig_max = self.nsig_max

        for _ in range(nsat):
            if ppos + 2 > len(payload):
                break
            svid = payload[ppos]
            b1 = payload[ppos + 1]
            nobs = b1 >> 4
            sys_id = b1 & 0x0F
            ppos += 2

            sys = _BNX_SYS_MAP.get(sys_id)
            sat = prn2sat(sys, svid) if (sys is not None and sys in self.sig_tab) else 0
            sig_map = _BNX_SIG_MAP.get(sys, {}) if sys is not None else {}

            row_P = [0.0] * nsig_max
            row_L = [0.0] * nsig_max
            row_D = [0.0] * nsig_max
            row_S = [0.0] * nsig_max
            row_lli = [0] * nsig_max

            pr0 = 0.0
            has_data = False
            fcn = self.glo_fcn.get(svid, 0) if sys == uGNSS.GLO else 0

            for j in range(nobs):
                sh = payload[ppos]
                ppos += 1
                fl = payload[ppos]
                has_dop = bool(fl & 0x04)
                has_slip = bool(fl & 0x40)
                fl_bytes = 1 + (1 if (fl & 0x80) else 0) + (1 if has_slip else 0)

                sb_start = ppos + fl_bytes
                snr_hi = payload[sb_start]
                snr_lo_byte = payload[sb_start + 1]
                snr = (((snr_hi << 2) | (snr_lo_byte >> 6)) & 0x3FF) * 0.1
                lli = 1 if has_slip else 0

                if j == 0:
                    v = int.from_bytes(payload[sb_start + 1:sb_start + 9], 'big')
                    pr0 = ((v >> 24) & 0xFFFFFFFFF) * 0.001
                    cp_r = v & 0xFFFFFF
                    if cp_r & 0x800000:
                        cp_r -= 0x1000000
                    pr = pr0
                    cp_m = pr0 + cp_r * 2e-5
                    pos_after_cp = sb_start + 9
                else:
                    v = int.from_bytes(payload[sb_start + 1:sb_start + 6], 'big') & 0xFFFFFFFFF
                    dpr = v >> 24
                    if dpr & 0x800:
                        dpr -= 0x1000
                    dcp = v & 0x3FFFFF
                    if dcp & 0x200000:
                        dcp -= 0x400000
                    pr = pr0 + dpr * 0.001
                    cp_m = pr + dcp * 2e-5
                    pos_after_cp = sb_start + 6

                if has_dop:
                    dop = int.from_bytes(
                        payload[pos_after_cp:pos_after_cp + 3], 'big', signed=True
                    ) / 256.0
                    ppos = pos_after_cp + 3
                else:
                    dop = 0.0
                    ppos = pos_after_cp

                if sat <= 0:
                    continue
                usig = sig_map.get(sh & 0x3F)
                if usig is None:
                    continue
                col = self.sig_col.get((sys, usig))
                if col is None:
                    continue

                cache_key = (sys, usig, fcn)
                wl = self._freq_cache.get(cache_key)
                if wl is None:
                    rsig = rSigRnx(sys, uTYP.L, usig)
                    wl = rsig.wavelength(fcn if sys == uGNSS.GLO else None)
                    self._freq_cache[cache_key] = wl

                row_P[col] = pr
                row_L[col] = cp_m / wl if wl else 0.0
                row_D[col] = dop
                row_S[col] = snr
                row_lli[col] = lli
                has_data = True

            if has_data:
                sats.append(sat)
                rows_P.append(row_P)
                rows_L.append(row_L)
                rows_D.append(row_D)
                rows_S.append(row_S)
                rows_lli.append(row_lli)

        if not sats or not self.flg_rnxobs:
            return None

        order = sorted(range(len(sats)), key=sats.__getitem__)
        obs = Obs()
        obs.time = time
        obs.sig = self.sig_tab
        obs.sat = np.array([sats[i] for i in order], dtype=np.int32)
        obs.P = np.array([rows_P[i] for i in order], dtype=np.float64)
        obs.L = np.array([rows_L[i] for i in order], dtype=np.float64)
        obs.D = np.array([rows_D[i] for i in order], dtype=np.float64)
        obs.S = np.array([rows_S[i] for i in order], dtype=np.float64)
        obs.lli = np.array([rows_lli[i] for i in order], dtype=np.int32)

        self.re.rnx_obs_header(obs.time, self.fh_rnxobs)
        self.re.rnx_obs_body(obs, self.fh_rnxobs)
        self.nepoch += 1
        return obs


def decode(f, opt, args):
    """Decode a single BINEX file into RINEX observation file."""
    bdir, fname = os.path.split(f)
    prefix = str(Path(bdir) / Path(fname).stem) if bdir else Path(fname).stem

    opt_local = rcvOpt()
    for attr in dir(opt):
        if attr.startswith('flg_') or attr == 'useL1CB':
            setattr(opt_local, attr, getattr(opt, attr))

    bnx = bnxDec(opt=opt_local, prefix=prefix, gnss_t=args.gnss)

    with open(f, 'rb') as fh:
        msg = fh.read()
    mv = memoryview(msg)

    print(f"Pre-scanning {f}")
    frames = scan_bnx_frames(msg, skip_crc=getattr(args, 'skip_crc', False))
    for rec_id, p, rlen, be in frames:
        payload = bytes(mv[p:p + rlen])
        if rec_id == 0x00:
            bnx.parse_rec_00(payload, be)
        elif rec_id == 0x01:
            bnx.parse_rec_01_glo_fcn(payload)
        elif rec_id == 0x7F and rlen > 0 and payload[0] == 0x05:
            bnx.scan_rec_7f05(payload)

    bnx.finalize_scan()

    print(f"Decoding     {f}")
    for rec_id, p, rlen, be in frames:
        if rec_id == 0x7F and rlen > 0 and msg[p] == 0x05:
            bnx.decode_rec_7f05(bytes(mv[p:p + rlen]))

    bnx.file_close()
    print(f"  -> {prefix}.obs ({bnx.nepoch} epochs)")


def main():
    parser = argparse.ArgumentParser(description="BINEX converter")
    parser.add_argument("inpFileName",
                        help="Input BINEX file(s) (wildcards allowed)")
    parser.add_argument("-g", "--gnss", default='GRECIJ',
                        help="GNSS [GRECIJ]")
    parser.add_argument("-j", "--jobs", default=int(mp.cpu_count() / 2),
                        type=int, help='Max. number of parallel processes')
    parser.add_argument("--no-nav", action='store_true',
                        help="Skip navigation message decoding (RINEX obs only)")
    parser.add_argument("--skip-crc", action='store_true',
                        help="Skip CRC checksum verification for faster decoding")

    args = parser.parse_args()

    opt = rcvOpt()
    opt.flg_rnxobs = True
    opt.flg_rnxnav = False

    files = glob(args.inpFileName)
    if len(files) == 1:
        decode(files[0], opt, args)
    elif files:
        with mp.Pool(processes=args.jobs) as pool:
            pool.starmap(decode, [(f, opt, args) for f in files])


if __name__ == "__main__":
    main()
