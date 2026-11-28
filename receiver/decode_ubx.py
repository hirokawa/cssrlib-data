#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
u-blox Receiver UBX messages decoder

 [1] u-blox X20 HPG 2.12, High precision GNSS receiver
     Interface description, UBXDOC-304424225-21799, R01
 [2] u-blox X20 HPG 2.02, High precision GNSS receiver
     Interface description, UBXDOC-304424225-19967, R02, September, 2025

@author Rui Hirokawa
"""

import argparse
import bitstruct.c as bs
from glob import glob
from itertools import accumulate
import multiprocessing as mp
import numpy as np
import os
from pathlib import Path
import struct as st

from cssrlib.gnss import uGNSS, uTYP, prn2sat, Obs, rSigRnx, gpst2time, uSIG
from cssrlib.rawnav import rcvDec, rcvOpt

CPSTD_VALID = 0.2           # stdev threshold of valid carrier-phase

_ST_LEN = st.Struct('<H')
_ST_CLSID = st.Struct('<BB')
_ST_RAWX_HDR = st.Struct('<dHbBBB')
_ST_RAWX_MEAS = st.Struct('<ddfBBBBHBBBBB')
_ST_SFRBX_HDR = st.Struct('<BBBBBBB')
_ST_L6_HDR = st.Struct('<BBHLBBH')
_ST_TIMEGPS = st.Struct('<LlhbBL')

_SWAP_ST = {n: (st.Struct(f'<{n}L'), st.Struct(f'>{n}L'))
            for n in (3, 4, 8, 9, 10, 16, 19)}


def _swap_u32(buff, offset, n):
    pair = _SWAP_ST.get(n)
    if pair is None:
        pair = (st.Struct(f'<{n}L'), st.Struct(f'>{n}L'))
        _SWAP_ST[n] = pair
    return pair[1].pack(*pair[0].unpack_from(buff, offset))


_GNSS_T = {
    0: uGNSS.GPS,
    1: uGNSS.SBS,
    2: uGNSS.GAL,
    3: uGNSS.BDS,
    5: uGNSS.QZS,
    6: uGNSS.GLO,
    7: uGNSS.IRN,
}


def _build_sat_lut():
    ranges = {
        0: (uGNSS.GPS, 1, 32, 0),
        1: (uGNSS.SBS, 120, 158, 0),
        2: (uGNSS.GAL, 1, 36, 0),
        3: (uGNSS.BDS, 1, 63, 0),
        5: (uGNSS.QZS, 1, 10, 192),
        6: (uGNSS.GLO, 1, 32, 0),
        7: (uGNSS.IRN, 1, 14, 0),
    }
    lut = []
    for gnss in range(8):
        if gnss not in ranges:
            lut.append(tuple((uGNSS.NONE, 0, 0) for _ in range(256)))
            continue
        sys, lo, hi, ofst = ranges[gnss]
        row = []
        for svid in range(256):
            prn = svid + ofst
            sat = prn2sat(sys, prn) if lo <= svid <= hi else 0
            row.append((sys, prn, sat))
        lut.append(tuple(row))
    return tuple(lut)


_SAT_LUT = _build_sat_lut()


class ubx(rcvDec):
    """ class for u-blox Binary Format (UBX) decoder """
    tow = -1
    week = -1

    def __init__(self, opt=None, prefix='', gnss_t='GECJ'):
        super().__init__(opt, prefix, gnss_t)

        sig_tbl = {
            uGNSS.GPS: {0: uSIG.L1C, 3: uSIG.L2L, 4: uSIG.L2S, 6: uSIG.L5I,
                        7: uSIG.L5Q},
            uGNSS.SBS: {0: uSIG.L1C},
            uGNSS.GAL: {0: uSIG.L1C, 1: uSIG.L1B, 3: uSIG.L5I, 4: uSIG.L5Q,
                        5: uSIG.L7I, 6: uSIG.L7Q, 8: uSIG.L6B, 9: uSIG.L6C,
                        10: uSIG.L6A},
            uGNSS.BDS: {0: uSIG.L2I, 1: uSIG.L2I, 2: uSIG.L7I, 3: uSIG.L7I,
                        4: uSIG.L6I, 10: uSIG.L6I, 5: uSIG.L1P, 6: uSIG.L1D,
                        7: uSIG.L5P, 8: uSIG.L5D},
            uGNSS.QZS: {0: uSIG.L1C, 1: uSIG.L1Z, 4: uSIG.L2S, 5: uSIG.L2L,
                        8: uSIG.L5I, 9: uSIG.L5Q, 12: uSIG.L1E},
            uGNSS.GLO: {0: uSIG.L1C, 2: uSIG.L2C},
            uGNSS.IRN: {0: uSIG.L5A}
        }

        use_l1cb = getattr(self, 'useL1CB', False)
        qzs_sigs = ([uSIG.L1C, uSIG.L2L, uSIG.L5Q] if use_l1cb
                    else [uSIG.L1C, uSIG.L1E, uSIG.L2L, uSIG.L5Q])
        obs_tbl = {
            uGNSS.GPS: [uSIG.L1C, uSIG.L2L, uSIG.L5Q],
            uGNSS.SBS: [uSIG.L1C],
            uGNSS.GAL: [uSIG.L1C, uSIG.L5Q, uSIG.L7Q, uSIG.L6B],
            uGNSS.BDS: [uSIG.L1P, uSIG.L5P, uSIG.L6I],
            uGNSS.QZS: qzs_sigs,
            uGNSS.GLO: [uSIG.L1C, uSIG.L2C],
            uGNSS.IRN: [uSIG.L5A],
        }

        self.sig_t = {}
        for sys in sig_tbl.keys():
            if sys not in self.sig_tab.keys():
                continue

            self.sig_t[sys] = {}
            for key in sig_tbl[sys].keys():
                sig = sig_tbl[sys][key]
                self.sig_t[sys][key] = {
                    uTYP.C: rSigRnx(sys, uTYP.C, sig),
                    uTYP.L: rSigRnx(sys, uTYP.L, sig),
                    uTYP.D: rSigRnx(sys, uTYP.D, sig),
                    uTYP.S: rSigRnx(sys, uTYP.S, sig),
                }

        for sys in sig_tbl.keys():
            if sys not in self.sig_tab.keys():
                continue
            self.sig_tab[sys][uTYP.C] = []
            self.sig_tab[sys][uTYP.L] = []
            self.sig_tab[sys][uTYP.D] = []
            self.sig_tab[sys][uTYP.S] = []
            for sig in obs_tbl[sys]:
                self.sig_tab[sys][uTYP.C].append(rSigRnx(sys, uTYP.C, sig))
                self.sig_tab[sys][uTYP.L].append(rSigRnx(sys, uTYP.L, sig))
                self.sig_tab[sys][uTYP.D].append(rSigRnx(sys, uTYP.D, sig))
                self.sig_tab[sys][uTYP.S].append(rSigRnx(sys, uTYP.S, sig))

        self.nsig_max = max(
            (len(self.sig_tab[s][uTYP.L]) for s in self.sig_tab), default=0)
        self.nsig[uTYP.C] = self.nsig_max
        self.nsig[uTYP.L] = self.nsig_max
        self.nsig[uTYP.D] = self.nsig_max
        self.nsig[uTYP.S] = self.nsig_max

        self.sig_idx = {}
        for gnss, sys in _GNSS_T.items():
            if sys not in self.sig_tab:
                continue
            lst = self.sig_tab[sys][uTYP.L]
            for sigid, sig_dict in self.sig_t[sys].items():
                sig = sig_dict[uTYP.L]
                if sig in lst:
                    self.sig_idx[(gnss, sigid)] = lst.index(sig)
        if use_l1cb and uGNSS.QZS in self.sig_tab:
            self.sig_idx[(5, 12)] = 0

        self.bds_cnv1 = {k: bytearray(124) for k in range(uGNSS.BDSMAX + 1)}
        self.skip_crc = False
        self.lockt = {}
        self.halfc = {}
        self.has_nav = any((
            self.flg_rnxnav, self.flg_gpslnav, self.flg_gpscnav,
            self.flg_qzslnav, self.flg_qzscnav, self.flg_gale6,
            self.flg_galinav, self.flg_galfnav, self.flg_bdsb1c,
            self.flg_bdsb2a, self.flg_bdsd12, self.flg_gloca, self.flg_sbas,
        ))

    def sync(self, buff, k):
        return buff[k] == 0xB5 and buff[k+1] == 0x62

    def msg_len(self, msg, k):
        return _ST_LEN.unpack_from(msg, k+4)[0]+8

    def check_crc(self, msg, k):
        len_ = _ST_LEN.unpack_from(msg, k+4)[0]+8
        if k + len_ > len(msg):
            return False
        i = k+len_-2
        s = msg[k+2:i]
        if (sum(s) & 0xff) != msg[i] or (sum(accumulate(s)) & 0xff) != msg[i+1]:
            if self.monlevel > 0:
                print("checksum error.")
            return False
        return True

    def svid2prn(self, gnss, svid):
        sys = _GNSS_T.get(gnss, uGNSS.NONE)
        prn = svid + 192 if sys == uGNSS.QZS else svid
        return sys, prn

    def decode_obs(self, buff, k=6):
        obs = Obs()
        obs.sig = self.sig_tab

        nsig_max = self.nsig_max
        self.nsig[uTYP.C] = nsig_max
        self.nsig[uTYP.L] = nsig_max
        self.nsig[uTYP.D] = nsig_max
        self.nsig[uTYP.S] = nsig_max

        tow, wn, leapS, nm, stat, ver = _ST_RAWX_HDR.unpack_from(buff, k)
        k += 16

        obs.time = gpst2time(wn, tow)
        self.tow = tow
        self.week = wn

        P = np.zeros((nm, nsig_max), dtype=np.float64)
        L = np.zeros((nm, nsig_max), dtype=np.float64)
        D = np.zeros((nm, nsig_max), dtype=np.float64)
        S = np.zeros((nm, nsig_max), dtype=np.float64)
        lli_arr = np.zeros((nm, nsig_max), dtype=np.int32)

        sat_row = {}
        sat_list = []
        sig_idx = self.sig_idx
        sat_lut = _SAT_LUT
        lockt_map = self.lockt
        halfc_map = self.halfc
        unpack_meas = _ST_RAWX_MEAS.unpack_from

        for _ in range(nm):
            pr_, cp_, dop_, gnss, svid, sigid, freqid, \
                locktime, cn0, sig_pr, sig_cp, sig_dop, trk = \
                unpack_meas(buff, k)
            k += 32

            idx = sig_idx.get((gnss, sigid))
            if idx is None or gnss >= 8:
                continue

            sys, prn, sat = sat_lut[gnss][svid]
            if sat == 0:
                continue

            # tracking status:
            # b0: pr-valid, b1: cp-valid, b2: half-cycle valid, b3: subHalfCyc
            if (trk & 1) == 0:
                pr_ = 0.0
            cp_std = sig_cp & 0x0f
            if ((trk & 2) == 0 or cp_ == -0.5 or cp_std == 0x0f or
                    cp_std * 0.004 > CPSTD_VALID):
                cp_ = 0.0

            key = (sat, idx)
            if cp_ != 0.0:
                halfc = trk & 8
                prev_l = lockt_map.get(key)
                prev_h = halfc_map.get(key)
                slip = 0x01 if (
                    locktime == 0 or
                    (prev_l is not None and locktime < prev_l) or
                    (prev_h is not None and halfc != prev_h)
                ) else 0
                lockt_map[key] = locktime
                halfc_map[key] = halfc
            else:
                slip = 0x01 if locktime == 0 else 0
                if key in lockt_map:
                    lockt_map[key] = 65535

            lli_ = slip | (0x02 if (trk & 4) == 0 else 0)

            row = sat_row.get(sat)
            if row is None:
                row = len(sat_list)
                sat_row[sat] = row
                sat_list.append(sat)

            P[row, idx] = pr_
            L[row, idx] = cp_
            D[row, idx] = dop_
            S[row, idx] = cn0
            lli_arr[row, idx] = lli_

        if not sat_list:
            return None

        sat_arr = np.array(sat_list, dtype=np.int32)
        order = np.argsort(sat_arr)
        obs.sat = sat_arr[order]
        obs.P = P[order]
        obs.L = L[order]
        obs.D = D[order]
        obs.S = S[order]
        obs.lli = lli_arr[order]

        return obs

    def decode_nav(self, buff, k=6):
        if self.week == -1 or not self.has_nav:
            return None

        gnss, svid, sigid, freqid, len_, ch, ver = \
            _ST_SFRBX_HDR.unpack_from(buff, k)
        k += 8

        if len_ == 0 or k + len_ * 4 > len(buff) - 2 or gnss >= 8:
            return None

        sys, prn, sat = _SAT_LUT[gnss][svid]
        if sat == 0:
            return None

        fh_ = None
        eph = None
        geph = None
        seph = None
        type_ = sigid
        blen = len_*4

        if sys == uGNSS.GPS:
            if sigid == 0 and self.flg_gpslnav:  # L1C/A
                b = _swap_u32(buff, k, len_)
                fh_ = self.fh_gpslnav
                type_ = 0
                if self.flg_rnxnav:
                    eph = self.rn.decode_gps_lnav(self.week, self.tow, sat, b)
            elif sigid == 4 and self.flg_gpscnav:  # L2M
                b = _swap_u32(buff, k, len_)
                fh_ = self.fh_gpscnav
                type_ = 1
                # eph = self.rn.decode_gps_cnav(self.week, self.tow, sat, b)
            elif sigid == 6 and self.flg_gpscnav:  # L5I
                b = _swap_u32(buff, k, len_)
                fh_ = self.fh_gpscnav
                type_ = 2
                if self.flg_rnxnav:
                    eph = self.rn.decode_gps_cnav(self.week, self.tow, sat, b)
        elif sys == uGNSS.GAL:
            if sigid in (1, 5) and self.flg_galinav:  # I/NAV (E1B / E5bI)
                b_ = bytearray(_swap_u32(buff, k, len_))
                b_[15:30] = b_[16:31]  # even 128bit, odd 128bit -> skip 8bit
                b_[30] = 0
                b = bytes(b_)
                fh_ = self.fh_galinav
                type_ = 0 if sigid == 1 else 2
                if self.flg_rnxnav:
                    eph = self.rn.decode_gal_inav(
                        self.week, self.tow, sat, type_, b)
            elif sigid == 3 and self.flg_galfnav:  # F/NAV (E5aI)
                b = _swap_u32(buff, k, len_)
                fh_ = self.fh_galfnav
                type_ = 1
                if self.flg_rnxnav:
                    eph = self.rn.decode_gal_fnav(
                        self.week, self.tow, sat, type_, b)
            elif sigid == 8 and self.flg_gale6:  # E6B
                b = _swap_u32(buff, k, len_)
                fh_ = self.fh_gale6
                type_ = 6
        elif sys == uGNSS.BDS:
            if sigid == 6 and self.flg_bdsb1c:  # B1Cd
                b = _swap_u32(buff, k, len_)
                fh_ = self.fh_bdsb1c
                type_ = 3
                buf_c = self.bds_cnv1[prn]
                if blen == 36:
                    buf_c[76:109] = b[:33]
                    buf_c[123] = 1
                    blen = 0
                elif blen == 76:
                    buf_c[:76] = b[:76]
                    buf_c[123] |= 2
                    blen = 0
                elif blen == 12:
                    prn_, soh = bs.unpack_from('u6u8', b, 0)
                    buf_c[109] = soh
                    b = bytes(buf_c)
                    buf_c[123] |= 4
                    blen = 110
                    if buf_c[123] == 7 and self.flg_rnxnav:
                        eph = self.rn.decode_bds_b1c(
                            self.week, self.tow, sat, b)
        elif sys == uGNSS.GLO:
            if sigid in (0, 2) and self.flg_gloca and self.flg_rnxnav:
                b = _swap_u32(buff, k, len_)
                freqid -= 7
                type_ = sigid
                geph = self.rn.decode_glo_fdma(
                    self.week, self.tow, sat, b, freqid)
        elif sys == uGNSS.SBS:
            if sigid == 0 and self.flg_sbas:  # L1C/A
                b = _swap_u32(buff, k, len_)
                fh_ = self.fh_sbas
                type_ = 0
                if self.flg_rnxnav:
                    seph = self.rn.decode_sbs_l1(self.week, self.tow, sat, b)
        elif sys == uGNSS.QZS:
            if sigid in (0, 12) and self.flg_qzslnav:  # L1C/A or L1C/B
                b = _swap_u32(buff, k, len_)
                fh_ = self.fh_gpslnav
                type_ = 0
                if self.flg_rnxnav:
                    eph = self.rn.decode_gps_lnav(self.week, self.tow, sat, b)
            elif sigid == 4 and self.flg_qzscnav:  # L2C
                b = _swap_u32(buff, k, len_)
                fh_ = self.fh_gpscnav
                type_ = 1
                if self.flg_rnxnav:
                    eph = self.rn.decode_gps_cnav(self.week, self.tow, sat, b)
            elif sigid == 8 and self.flg_qzscnav:  # L5I
                b = _swap_u32(buff, k, len_)
                fh_ = self.fh_gpscnav
                type_ = 2
                if self.flg_rnxnav:
                    eph = self.rn.decode_gps_cnav(self.week, self.tow, sat, b)

        if self.flg_rnxnav:
            if eph is not None:
                self.re.rnx_nav_body(eph, self.fh_rnxnav)
            if geph is not None:
                self.re.rnx_gnav_body(geph, self.fh_rnxnav)
            if seph is not None:
                self.re.rnx_snav_body(seph, self.fh_rnxnav)

        if fh_ is not None and blen > 0:
            if sys == uGNSS.SBS:
                if sigid == 0 and blen >= 29:
                    mt = (b[1] >> 2) & 0x3f
                    fh_.write(
                        f"{self.week:4d}{int(self.tow):7d}{prn:4d}"
                        f"{mt:3d} : {b[:29].hex().upper()}\n")
                else:
                    self.output_sbas(prn, b[:blen], fh_, 1)
            else:
                if ((sys in (uGNSS.GPS, uGNSS.QZS) and type_ in (1, 2)) or
                        (sys == uGNSS.GAL and type_ in (0, 2))):
                    fh_.write(
                        f"{self.week:4d}\t{int(self.tow+0.01):6d}\t{prn:3d}"
                        f"\t{type_:1d}\t{blen:3d}\t{b[:blen].hex()}\n")
                else:
                    fh_.write(
                        f"{self.week:4d}\t{int(self.tow+0.01):6d}\t{prn:3d}"
                        f"\t{blen:3d}\t{b[:blen].hex()}\n")

        if self.monlevel > 1:
            print(f"NAV gnss={gnss}:prn={svid:3d}({freqid:2d}):sig={sigid:2d}")

    def decode_l6msg(self, buff, k=6):
        if self.week == -1 or len(buff) < k + 264:
            return
        ver, svid, cno, timetag, gd, nc, chinfo = \
            _ST_L6_HDR.unpack_from(buff, k)
        k += 14
        msg_name = (chinfo >> 10) & 0x01
        err_status = (chinfo >> 12) & 0x03
        prn = svid + 192
        if self.monlevel > 1:
            print(f"L6 {prn}:{msg_name}")
        if self.flg_qzsl6 and err_status != 2:
            b = bytes(buff[k:k+250])
            self.fh_qzsl6.write(
                f"{self.week:4d}\t{int(self.tow+0.01):6d}\t{prn:3d}\t"
                f"{msg_name:1d}\t{250:3d}\t{b.hex()}\n")

    def decode_timegps(self, buff, k=6):
        """ decode NAV-TIMEGPS """
        itow, ftow, week, leaps, valid, tacc = \
            _ST_TIMEGPS.unpack_from(buff, k)
        if (valid & 0x03) == 0x03:
            self.week = week
            self.tow = itow*1e-3+ftow*1e-9
            self.time = gpst2time(self.week, self.tow)
        if (valid & 0x04) != 0:
            self.leaps = leaps
        return 0

    def decode(self, buff, len_, sys=[], prn=[]):
        cls_, id_ = _ST_CLSID.unpack_from(buff, 2)

        # print(f"cls={cls_:2x} id={id_:2x}")

        if cls_ == 0x01:  # UBX-NAV
            if id_ == 0x20:  # UBX-NAV-TIMEGPS
                self.decode_timegps(buff)
        elif cls_ == 0x02:  # UBX-RXM
            if id_ == 0x15:  # UBX-RXM-RAWX
                obs = self.decode_obs(buff)
                self.obs = obs
                if self.flg_rnxobs and obs is not None:
                    self.re.rnx_obs_header(obs.time, self.fh_rnxobs)
                    self.re.rnx_obs_body(obs, self.fh_rnxobs)
            elif id_ == 0x13:  # UBX-RXM-SFRBX
                if self.has_nav:
                    self.decode_nav(buff)
            elif id_ == 0x73:  # UBX-RXM-QZSSL6
                self.decode_l6msg(buff)
        return 0


def decode(f, opt, args):

    print("Decoding {}".format(f))

    bdir, fname = os.path.split(f)

    prefix = fname.removesuffix('.ubx')
    prefix = str(Path(bdir) / prefix) if bdir else prefix
    ubxdec = ubx(opt, prefix=prefix, gnss_t=args.gnss)
    ubxdec.monlevel = 1
    ubxdec.skip_crc = getattr(args, 'skip_crc', False)
    nep = 0
    nep_max = 0

    if fname.startswith('ubf9'):
        ubxdec.re.anttype = "JAVRINGANT_DM   JVDM"
        ubxdec.re.rectype = "UBLOX F9P           "
    elif fname.startswith('ux2'):
        ubxdec.re.anttype = "JAVRINGANT_DM   JVDM"
        ubxdec.re.rectype = "UBLOX X20P          "
    else:
        ubxdec.re.anttype = args.antenna
        ubxdec.re.rectype = args.receiver

    path = str(Path(bdir) / fname) if bdir else fname
    blen = os.path.getsize(path)
    with open(path, 'rb') as f:
        msg = f.read(blen)
        mv = memoryview(msg)
        find = msg.find
        unpack_len = _ST_LEN.unpack_from
        skip_crc = ubxdec.skip_crc
        mon = ubxdec.monlevel
        dec = ubxdec.decode
        k = 0
        while True:
            k = find(b'\xb5b', k)
            if k < 0 or k + 8 > blen:
                break
            len_ = unpack_len(msg, k+4)[0] + 8
            if k + len_ > blen:
                k += 2
                continue

            if not skip_crc:
                i = k + len_ - 2
                s = msg[k+2:i]
                if ((sum(s) & 0xff) != msg[i] or
                        (sum(accumulate(s)) & 0xff) != msg[i+1]):
                    if mon > 0:
                        print("checksum error.")
                    k += 2
                    continue

            dec(mv[k:k+len_], len_)
            k += len_

            nep += 1
            if nep_max > 0 and nep >= nep_max:
                break

    ubxdec.file_close()


def main():

    # Parse command line arguments
    #
    parser = argparse.ArgumentParser(description="u-blox UBX converter")

    # Input file and folder
    #
    parser.add_argument(
        "inpFileName",  help="Input UBX file(s) (wildcards allowed)")

    parser.add_argument("--receiver", default='unknown',
                        help="Receiver type [unknown]")
    parser.add_argument("--antenna", default='unknown',
                        help="Antenna type [unknown]")

    parser.add_argument("-g", "--gnss", default='GRECIJ',
                        help="GNSS [GRECIJ]")

    parser.add_argument("-j", "--jobs", default=int(mp.cpu_count() / 2),
                        type=int, help='Max. number of parallel processes')

    parser.add_argument("--useL1CB", action='store_true',
                        help="use L1C/B as like L1C/A for QZS")

    parser.add_argument("--no-nav", action='store_true',
                        help="Skip navigation/raw message decoding (RINEX obs only)")

    parser.add_argument("--skip-crc", action='store_true',
                        help="Skip Fletcher-8 checksum verification for faster decoding")

    # Retrieve all command line arguments
    #
    args = parser.parse_args()

    opt = rcvOpt()

    opt.flg_rnxobs = True
    opt.flg_rnxnav = not args.no_nav

    opt.flg_gpslnav = not args.no_nav
    opt.flg_gpscnav = not args.no_nav

    opt.flg_qzsl6 = False
    opt.flg_qzslnav = not args.no_nav
    opt.flg_qzscnav = not args.no_nav
    opt.flg_qzsl1s = False

    opt.flg_gale6 = not args.no_nav
    opt.flg_galinav = not args.no_nav
    opt.flg_galfnav = not args.no_nav

    opt.flg_bdsb1c = not args.no_nav
    opt.flg_bdsb2a = False
    opt.flg_bdsb2b = False
    opt.flg_bdsd12 = not args.no_nav

    opt.flg_gloca = not args.no_nav

    opt.flg_irnnav = False
    opt.flg_sbas = not args.no_nav

    opt.useL1CB = args.useL1CB

    # Start processing pool
    #
    files = glob(args.inpFileName)
    if len(files) == 1:
        decode(files[0], opt, args)
    elif files:
        with mp.Pool(processes=args.jobs) as pool:
            pool.starmap(decode, [(f, opt, args) for f in files])


# Call main function
#
if __name__ == "__main__":
    main()
