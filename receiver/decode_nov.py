#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Novatel Receiver messages decoder

 [1] NovAtel, OEM7 Commands and Logs Reference Manual v1A,
     November 2024

@author Rui Hirokawa
"""

from cssrlib.rawnav import rcvDec, rcvOpt
import argparse
import bitstruct.c as bs
from glob import glob
import math
import multiprocessing as mp
import numpy as np
import os
from pathlib import Path
import struct as st
import zlib

from cssrlib.gnss import uGNSS, uTYP, prn2sat, Obs, Eph, Geph, rSigRnx, \
    gpst2time, uSIG, timediff, gtime_t, copy_buff, bdt2time, bdt2gpst

CPSTD_VALID = 0.2           # stdev threshold of valid carrier-phase

_ST_HDR_SYNC = st.Struct('<BHBBH')
_ST_HDR_TIME = st.Struct('<BHI')
_ST_U32 = st.Struct('<I')
_ST_RANGE_OBS = st.Struct('<HHdfdffffI')
_ST_PSRXYZ = st.Struct('<IIddd')
_ST_GPSEPHEM = st.Struct('<IdIIIII16dI5dIdd')
_ST_QZSSEPHEM = st.Struct('<IdIIIII16dI5dIddBBBB')
_ST_GLOEPHEM = st.Struct('<HHBBHIIHBBII12dIIIII')
_ST_GALEPHEM = st.Struct('<IIIBBBBBBBBIIdddddddddddddddIdddIddddd')
_ST_BDSEPHEM = st.Struct('<IIdIddII3dII15d')
_ST_3I = st.Struct('<III')
_ST_2I = st.Struct('<II')
_ST_4I = st.Struct('<IIII')
_ST_2I2H = st.Struct('<IIHH')
_ST_GLORAW = st.Struct('<Bb')
_ST_SBAS2 = st.Struct('<IIBBHI')

_SYS_TBL = {
    0: uGNSS.GPS, 1: uGNSS.GLO, 2: uGNSS.SBS, 3: uGNSS.GAL,
    4: uGNSS.BDS, 5: uGNSS.QZS, 6: uGNSS.IRN,
}


def _build_sat_lut():
    lut = []
    for sys_idx in range(8):
        sys = _SYS_TBL.get(sys_idx, uGNSS.NONE)
        row = []
        for prn in range(256):
            prn_rnx = prn
            sat = 0
            if sys_idx == 0 and 1 <= prn <= 32:
                sat = prn2sat(sys, prn)
            elif sys_idx == 1:
                if 38 <= prn <= 61:
                    prn_rnx = prn - 37
                    sat = prn2sat(sys, prn_rnx)
                elif 1 <= prn <= 24:
                    sat = prn2sat(sys, prn)
            elif sys_idx == 2 and 120 <= prn <= 158:
                sat = prn2sat(sys, prn)
            elif sys_idx == 3 and 1 <= prn <= 36:
                sat = prn2sat(sys, prn)
            elif sys_idx == 4 and 1 <= prn <= 63:
                sat = prn2sat(sys, prn)
            elif sys_idx == 5 and 193 <= prn <= 202:
                sat = prn2sat(sys, prn)
            elif sys_idx == 6 and 1 <= prn <= 14:
                sat = prn2sat(sys, prn)
            row.append((sys, prn_rnx, sat))
        lut.append(tuple(row))
    return tuple(lut)


_SAT_LUT = _build_sat_lut()


class nov(rcvDec):
    """ class for Novatel Binary Format decoder """
    tow = -1
    week = -1

    def __init__(self, opt=None, prefix='', gnss_t='GECJ'):
        super().__init__(opt, prefix, gnss_t)

        self.sys_tbl = dict(_SYS_TBL)

        sig_tbl = {
            uGNSS.GPS: {0: uSIG.L1C, 5: uSIG.L2P, 9: uSIG.L2W, 14: uSIG.L5Q,
                        16: uSIG.L1L, 17: uSIG.L2S},
            uGNSS.SBS: {0: uSIG.L1C, 6: uSIG.L5I},
            uGNSS.GAL: {2: uSIG.L1C, 6: uSIG.L6B, 7: uSIG.L6C, 12: uSIG.L5Q,
                        17: uSIG.L7Q, 20: uSIG.L8Q},
            uGNSS.BDS: {0: uSIG.L2I, 1: uSIG.L7I, 2: uSIG.L6I,
                        4: uSIG.L2I, 5: uSIG.L7I, 6: uSIG.L6I, 7: uSIG.L1P,
                        9: uSIG.L5P, 11: uSIG.L7D},
            uGNSS.QZS: {0: uSIG.L1C, 14: uSIG.L5Q, 16: uSIG.L1L, 17: uSIG.L2S,
                        27: uSIG.L6L},
            uGNSS.GLO: {0: uSIG.L1C, 1: uSIG.L2C, 5: uSIG.L2P, 6: uSIG.L3Q},
            uGNSS.IRN: {0: uSIG.L5A}
        }

        obs_tbl = {
            uGNSS.GPS: [uSIG.L1C, uSIG.L2W, uSIG.L2S, uSIG.L5Q],
            uGNSS.SBS: [uSIG.L1C, uSIG.L5I],
            uGNSS.GAL: [uSIG.L1C, uSIG.L5Q, uSIG.L7Q, uSIG.L8Q, uSIG.L6B],
            uGNSS.BDS: [uSIG.L2I, uSIG.L1P, uSIG.L5P, uSIG.L6I, uSIG.L7D,
                        uSIG.L7I],
            uGNSS.QZS: [uSIG.L1C, uSIG.L2S, uSIG.L5Q],
            uGNSS.GLO: [uSIG.L1C, uSIG.L2C, uSIG.L2P],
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
        for sys_idx, sys in _SYS_TBL.items():
            if sys not in self.sig_tab:
                continue
            lst = self.sig_tab[sys][uTYP.L]
            for code, sig_dict in self.sig_t[sys].items():
                sig = sig_dict[uTYP.L]
                if sig in lst:
                    self.sig_idx[(sys_idx, code)] = lst.index(sig)

        self.bds_cnv1 = {k: bytearray(124) for k in range(uGNSS.BDSMAX + 1)}

        self.head_len = 28
        self.time_p = gtime_t()
        self.sbas_frm = {}
        self.skip_crc = False
        self.lockt = {}
        self.halfc = {}
        self.has_nav = any((
            self.flg_rnxnav, self.flg_gpslnav, self.flg_gpscnav,
            self.flg_qzslnav, self.flg_qzscnav, self.flg_gale6,
            self.flg_galinav, self.flg_galfnav, self.flg_bdsb1c,
            self.flg_bdsb2a, self.flg_bdsb2b, self.flg_bdsd12,
            self.flg_gloca, self.flg_sbas,
        ))

    def sync(self, buff, k):
        return buff[k] == 0xAA and buff[k+1] == 0x44 and buff[k+2] == 0x12

    def msg_len(self, msg, k):
        return msg[k+3] + st.unpack_from('<H', msg, k+8)[0]

    def crc32(self, data, len_=None):
        buf = data if (len_ is None or len_ == len(data)) else \
            memoryview(data)[:len_]
        return zlib.crc32(buf, 0xffffffff) ^ 0xffffffff

    def check_crc(self, msg, k):
        hlen = msg[k+3]
        plen = hlen + st.unpack_from('<H', msg, k+8)[0]
        if hlen < 28 or k + plen + 4 > len(msg):
            return False
        crc_ = _ST_U32.unpack_from(msg, k+plen)[0]
        crc = zlib.crc32(memoryview(msg)[k:k+plen], 0xffffffff) ^ 0xffffffff
        if crc_ != crc:
            if self.monlevel > 0:
                print("checksum error.")
            return False
        return True

    def decode_obs(self, buff):
        """ decode RANGEB """
        k = self.head_len

        obs = Obs()
        obs.time = self.time
        obs.sig = self.sig_tab

        nsig_max = self.nsig_max
        self.nsig[uTYP.C] = nsig_max
        self.nsig[uTYP.L] = nsig_max
        self.nsig[uTYP.D] = nsig_max
        self.nsig[uTYP.S] = nsig_max

        nobs = _ST_U32.unpack_from(buff, k)[0]
        if nobs == 0:
            return None
        k += 4

        P = np.zeros((nobs, nsig_max), dtype=np.float64)
        L = np.zeros((nobs, nsig_max), dtype=np.float64)
        D = np.zeros((nobs, nsig_max), dtype=np.float64)
        S = np.zeros((nobs, nsig_max), dtype=np.float64)
        lli_arr = np.zeros((nobs, nsig_max), dtype=np.int32)

        sat_row = {}
        sat_list = []
        sig_idx = self.sig_idx
        sat_lut = _SAT_LUT
        lockt_map = self.lockt
        halfc_map = self.halfc
        unpack_obs = _ST_RANGE_OBS.unpack_from
        mon = self.monlevel

        for _ in range(nobs):
            prn, gfrq, pr_, sig_pr, adr_, sig_adr, dop_, cn0, lockt, status = \
                unpack_obs(buff, k)
            k += 44

            sys_ = (status >> 16) & 0x7
            code = (status >> 21) & 0x1f
            idx = sig_idx.get((sys_, code))
            if idx is None or prn >= 256:
                continue

            sys, prn_rnx, sat = sat_lut[sys_][prn]
            if sat == 0:
                continue

            ch = (status >> 4) & 0x3f
            plock = (status >> 10) & 0x1
            parity = (status >> 11) & 0x1
            clock = (status >> 12) & 0x1
            halfc = (status >> 28) & 0x1

            if mon > 1:
                print(f"{sys_} {prn_rnx:3d} {code:2d} {ch:2d} {gfrq:2d}")

            if not clock:
                pr_ = 0.0
            if not plock:
                adr_ = 0.0
                dop_ = 0.0

            key = (sat, idx, ch)
            if plock:
                prev_l = lockt_map.get(key)
                prev_h = halfc_map.get(key)
                slip = 0x01 if (
                    lockt == 0.0 or
                    (prev_l is not None and lockt < prev_l) or
                    (prev_h is not None and halfc != prev_h)
                ) else 0
                lockt_map[key] = lockt
                halfc_map[key] = halfc
            else:
                slip = 0x01 if lockt == 0.0 else 0
                if key in lockt_map:
                    lockt_map[key] = float('inf')

            lli_ = slip | (0x02 if not parity else 0)

            row = sat_row.get(sat)
            if row is None:
                row = len(sat_list)
                sat_row[sat] = row
                sat_list.append(sat)

            P[row, idx] = pr_
            L[row, idx] = -adr_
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

    def decode_gpsephem(self, buff, k, sys=uGNSS.GPS):
        """ decode GPSEPHEM (7) and QZSSEPHEMERIS (1336) """
        if sys == uGNSS.QZS:
            (prn, tow, health, iode1, iode2, week, zweek, toe, A, deln, M0,
             ecc, omg, cuc, cus, crc, crs, cic, cis, i0, idot, OMG0, OMGd,
             iodc, toc, tgd, af0, af1, af2, as_flg, N, ura, fit_int,
             _, _, _) = _ST_QZSSEPHEM.unpack_from(buff, k)
            if not (193 <= prn <= 202):
                return None
        else:
            (prn, tow, health, iode1, iode2, week, zweek, toe, A, deln, M0,
             ecc, omg, cuc, cus, crc, crs, cic, cis, i0, idot, OMG0, OMGd,
             iodc, toc, tgd, af0, af1, af2, as_flg, N, ura) = \
                _ST_GPSEPHEM.unpack_from(buff, k)
            fit_int = 0
            if not (1 <= prn <= 32):
                return None

        sat = prn2sat(sys, prn)
        eph = Eph(sat)
        eph.iode = iode1
        eph.iodc = iodc
        eph.week = week
        eph.toes = toe
        eph.toe = gpst2time(week, toe)
        wk_toc = week
        if toc - toe > 302400.0:
            wk_toc -= 1
        elif toc - toe < -302400.0:
            wk_toc += 1
        eph.toc = gpst2time(wk_toc, toc)
        eph.tot = gpst2time(zweek, tow)
        eph.A = A
        eph.deln = deln
        eph.M0 = M0
        eph.e = ecc
        eph.omg = omg
        eph.cuc = cuc
        eph.cus = cus
        eph.crc = crc
        eph.crs = crs
        eph.cic = cic
        eph.cis = cis
        eph.i0 = i0
        eph.idot = idot
        eph.OMG0 = OMG0
        eph.OMGd = OMGd
        eph.tgd = tgd
        eph.af0 = af0
        eph.af1 = af1
        eph.af2 = af2
        eph.sva = math.sqrt(ura) if ura >= 0.0 else 0.0
        eph.svh = health
        eph.code = 1
        eph.l2p = 0
        eph.fit = fit_int
        eph.mode = 0
        return eph

    def decode_gloephem(self, buff, k):
        """ decode GLOEPHEMERIS (723) """
        (sloto, freqo, sat_type, _, eweek, etime, toffset, nt, _, _, issue,
         health, px, py, pz, vx, vy, vz, ax, ay, az, tau_n, dtau_n, gamma,
         tk, p_flg, ft, age, flags) = _ST_GLOEPHEM.unpack_from(buff, k)

        prn = sloto - 37 if 38 <= sloto <= 61 else sloto
        if not (1 <= prn <= 24):
            return None

        sat = prn2sat(uGNSS.GLO, prn)
        geph = Geph(sat)
        geph.iode = issue & 0x7f
        geph.frq = freqo - 7
        geph.svh = health
        geph.sva = ft
        geph.age = float(age)
        geph.flag = flags
        toes = etime * 1e-3
        geph.toes = toes
        geph.toe = gpst2time(eweek, toes)
        geph.tof = self.time
        geph.pos = np.array([px, py, pz])
        geph.vel = np.array([vx, vy, vz])
        geph.acc = np.array([ax, ay, az])
        geph.taun = tau_n
        geph.gamn = gamma
        geph.dtaun = dtau_n
        geph.mode = 0
        return geph

    def decode_galephem(self, buff, k):
        """ decode GALEPHEMERIS (1122) """
        (svid, fnav_rcvd, inav_rcvd, e1b_h, e5a_h, e5b_h, e1b_dvs, e5a_dvs,
         e5b_dvs, sisa, _, iodnav, t0e, rootA, deln, M0, ecc, omg, cuc, cus,
         crc, crs, cic, cis, i0, idot, OMG0, OMGd, t0c_fnav, af0_fnav,
         af1_fnav, af2_fnav, t0c_inav, af0_inav, af1_inav, af2_inav,
         bgd_e1e5a, bgd_e1e5b) = _ST_GALEPHEM.unpack_from(buff, k)

        if not (1 <= svid <= 36):
            return ()

        sat = prn2sat(uGNSS.GAL, svid)
        wk = self.week
        t0e_f = float(t0e)
        if t0e_f - self.tow > 302400.0:
            wk -= 1
        elif t0e_f - self.tow < -302400.0:
            wk += 1

        sva = self.rn.sisa2sva(sisa)
        A = rootA ** 2
        toe = gpst2time(wk, t0e_f)
        ephs = []

        if inav_rcvd:
            eph = Eph(sat)
            eph.mode = 0
            eph.code = 1 | (1 << 9)
            eph.week = wk
            eph.iode = iodnav
            eph.iodc = iodnav
            eph.toes = t0e_f
            eph.toe = toe
            wk_toc = wk
            t0c_f = float(t0c_inav)
            if t0c_f - t0e_f > 302400.0:
                wk_toc -= 1
            elif t0c_f - t0e_f < -302400.0:
                wk_toc += 1
            eph.toc = gpst2time(wk_toc, t0c_f)
            eph.tot = self.time
            eph.A = A
            eph.deln = deln
            eph.M0 = M0
            eph.e = ecc
            eph.omg = omg
            eph.i0 = i0
            eph.idot = idot
            eph.OMG0 = OMG0
            eph.OMGd = OMGd
            eph.cuc = cuc
            eph.cus = cus
            eph.crc = crc
            eph.crs = crs
            eph.cic = cic
            eph.cis = cis
            eph.af0 = af0_inav
            eph.af1 = af1_inav
            eph.af2 = af2_inav
            eph.tgd = bgd_e1e5a
            eph.tgd_b = bgd_e1e5b
            eph.sva = sva
            eph.svh = (e5b_h << 7) | (e5b_dvs << 6) | (e1b_h << 1) | e1b_dvs
            ephs.append(eph)

        if fnav_rcvd:
            eph = Eph(sat)
            eph.mode = 1
            eph.code = 2 | (1 << 8)
            eph.week = wk
            eph.iode = iodnav
            eph.iodc = iodnav
            eph.toes = t0e_f
            eph.toe = toe
            wk_toc = wk
            t0c_f = float(t0c_fnav)
            if t0c_f - t0e_f > 302400.0:
                wk_toc -= 1
            elif t0c_f - t0e_f < -302400.0:
                wk_toc += 1
            eph.toc = gpst2time(wk_toc, t0c_f)
            eph.tot = self.time
            eph.A = A
            eph.deln = deln
            eph.M0 = M0
            eph.e = ecc
            eph.omg = omg
            eph.i0 = i0
            eph.idot = idot
            eph.OMG0 = OMG0
            eph.OMGd = OMGd
            eph.cuc = cuc
            eph.cus = cus
            eph.crc = crc
            eph.crs = crs
            eph.cic = cic
            eph.cis = cis
            eph.af0 = af0_fnav
            eph.af1 = af1_fnav
            eph.af2 = af2_fnav
            eph.tgd = bgd_e1e5a
            eph.tgd_b = 0.0
            eph.sva = sva
            eph.svh = (e5a_h << 4) | (e5a_dvs << 3)
            ephs.append(eph)

        return ephs

    def decode_bdsephem(self, buff, k):
        """ decode BDSEPHEMERIS (1696) """
        (satid, bdt_week, ura, health, tgd1, tgd2, aodc, toc, a0, a1, a2,
         aode, toe, rootA, ecc, omg, deln, M0, OMG0, OMGd, i0, idot, cuc,
         cus, crc, crs, cic, cis) = _ST_BDSEPHEM.unpack_from(buff, k)

        if not (1 <= satid <= 63):
            return None

        sat = prn2sat(uGNSS.BDS, satid)
        eph = Eph(sat)
        eph.week = bdt_week
        eph.iode = aode
        eph.iodc = aodc
        toe_f = float(toe)
        toc_f = float(toc)
        eph.toes = toe_f
        eph.toe = bdt2gpst(bdt2time(bdt_week, toe_f))
        wk_toc = bdt_week
        if toc_f - toe_f > 302400.0:
            wk_toc -= 1
        elif toc_f - toe_f < -302400.0:
            wk_toc += 1
        eph.toc = bdt2gpst(bdt2time(wk_toc, toc_f))
        eph.tot = self.time
        eph.A = rootA ** 2
        eph.e = ecc
        eph.omg = omg
        eph.deln = deln
        eph.M0 = M0
        eph.OMG0 = OMG0
        eph.OMGd = OMGd
        eph.i0 = i0
        eph.idot = idot
        eph.cuc = cuc
        eph.cus = cus
        eph.crc = crc
        eph.crs = crs
        eph.cic = cic
        eph.cis = cis
        eph.af0 = a0
        eph.af1 = a1
        eph.af2 = a2
        eph.sva = ura
        eph.svh = health
        eph.tgd = tgd1
        eph.tgd_b = tgd2
        eph.mode = 0
        return eph

    def decode_gps_lnav(self, buff, sys, prn, k):
        sat = prn2sat(sys, prn)
        msg = bytearray(40)
        i = k*8
        j = 2
        for _ in range(10):
            d = bs.unpack_from('u24', buff, i)[0]
            i += 24
            bs.pack_into('u24', msg, j, d)
            j += 32

        if self.flg_rnxnav:
            eph = self.rn.decode_gps_lnav(self.week, self.tow, sat, msg)
            if eph is not None:
                self.re.rnx_nav_body(eph, self.fh_rnxnav)

    def decode_gps_cnav(self, buff, sys, prn, src, k):
        sat = prn2sat(sys, prn)

        type_ = 0 if src in (69, 14787) else 1
        blen = 38

        msg = bytearray(40)
        msg[:blen] = buff[k:k+blen]

        if (sys == uGNSS.GPS and self.flg_gpscnav) or \
                (sys == uGNSS.QZS and self.flg_qzscnav):
            self.fh_gpscnav.write(
                f"{self.week:4d}\t{int(self.tow):6d}\t{prn:3d}\t"
                f"{type_:1d}\t{blen:3d}\t{bytes(msg[:blen]).hex()}\n")

        if self.flg_rnxnav:
            eph = self.rn.decode_gps_cnav(
                self.week, self.tow, sat, msg)
            if eph is not None:
                self.re.rnx_nav_body(eph, self.fh_rnxnav)

    def decode(self, buff, len_, sys=[], prn=[]):

        len_h, id_ = st.unpack_from('<BH', buff, 3)
        sts, week, tow = _ST_HDR_TIME.unpack_from(buff, 13)
        if sts == 20 or week == 0:
            return -1
        tow *= 1e-3
        self.head_len = len_h
        self.week = week
        self.tow = tow
        self.time = gpst2time(self.week, self.tow)

        if id_ == 43:  # RANGEB
            obs = self.decode_obs(buff)
            if obs is not None and self.flg_rnxobs:
                self.re.rnx_obs_header(obs.time, self.fh_rnxobs)
                self.re.rnx_obs_body(obs, self.fh_rnxobs)
            return 0

        elif id_ == 243:  # PSRXYZ: Pseudorange Cartesian position and velocity
            pstat, ptype, px, py, pz = _ST_PSRXYZ.unpack_from(buff, len_h)
            if pstat == 0 and hasattr(self, 're'):
                self.re.pos = np.array([px, py, pz])
            return 0

        if not self.has_nav:
            return 0

        if id_ == 7:  # GPS L1 C/A ephemeris
            if self.flg_rnxnav and uGNSS.GPS in self.sys_t:
                eph = self.decode_gpsephem(buff, len_h, uGNSS.GPS)
                if eph is not None:
                    self.re.rnx_nav_body(eph, self.fh_rnxnav)

        elif id_ == 8:  # IONUTC
            pass

        elif id_ == 25:  # RAWGPSSUBFRAME
            if self.flg_gpslnav or self.flg_rnxnav:
                k = len_h
                _, prn, sid = _ST_3I.unpack_from(buff, k)
                k += 12
                self.decode_gps_lnav(buff, uGNSS.GPS, prn, k)

        elif id_ == 47:  # PSRPOS: Pseudorange position
            pass

        elif id_ == 93:  # RXSTATUS
            pass

        elif id_ == 128:  # RXCONFIG
            pass

        elif id_ == 719:  # GLOCLOCK: GLONASS L1 C/A clock information
            pass

        elif id_ == 722:  # GLORAWSTRING
            if self.flg_gloca and self.flg_rnxnav:
                k = len_h
                slot, freq = _ST_GLORAW.unpack_from(buff, k)
                k += 2
                msg = bytearray(12)
                msg[:11] = buff[k:k+11]

                sat = prn2sat(uGNSS.GLO, slot)
                geph = self.rn.decode_glo_fdma(self.week, self.tow,
                                               sat, msg, freq)
                if geph is not None:
                    self.re.rnx_gnav_body(geph, self.fh_rnxnav)

        elif id_ == 723:  # GLONASS ephemeris
            if self.flg_rnxnav and uGNSS.GLO in self.sys_t:
                geph = self.decode_gloephem(buff, len_h)
                if geph is not None:
                    self.re.rnx_gnav_body(geph, self.fh_rnxnav)

        elif id_ == 963:  # HWMONITOR
            pass

        elif id_ == 1122:  # GAL ephemeris
            if self.flg_rnxnav and uGNSS.GAL in self.sys_t:
                for eph in self.decode_galephem(buff, len_h):
                    self.re.rnx_nav_body(eph, self.fh_rnxnav)

        elif id_ == 1330:  # QZSSRAWSUBFRAME
            if self.flg_qzslnav or self.flg_rnxnav:
                k = len_h
                prn, sid = _ST_2I.unpack_from(buff, k)
                k += 8
                self.decode_gps_lnav(buff, uGNSS.QZS, prn, k)

        elif id_ == 1336:  # QZSS ephemeris
            if self.flg_rnxnav and uGNSS.QZS in self.sys_t:
                eph = self.decode_gpsephem(buff, len_h, uGNSS.QZS)
                if eph is not None:
                    self.re.rnx_nav_body(eph, self.fh_rnxnav)

        elif id_ == 1413:  # GALFNAVRAWPAGE
            if uGNSS.GAL not in self.sys_t:
                return 0
            if not self.flg_galfnav and not self.flg_rnxnav:
                return 0

            k = len_h
            ch, prn = _ST_2I.unpack_from(buff, k)
            k += 8
            sat = prn2sat(uGNSS.GAL, prn)

            msg = bytearray(31)
            msg[:27] = buff[k:k+27]

            if self.flg_galfnav:
                self.fh_galfnav.write(
                    f"{self.week:4d}\t{int(self.tow):6d}\t{prn:3d}\t"
                    f"{27:3d}\t{bytes(msg[:27]).hex()}\n")

            if self.flg_rnxnav:
                eph = self.rn.decode_gal_fnav(self.week, self.tow, sat, 1, msg)
                if eph is not None:
                    self.re.rnx_nav_body(eph, self.fh_rnxnav)

        elif id_ == 1414:  # GALINAVRAWWORD
            if uGNSS.GAL not in self.sys_t:
                return 0
            if not self.flg_galinav and not self.flg_rnxnav:
                return 0

            k = len_h
            ch, prn, src = _ST_3I.unpack_from(buff, k)
            k += 12
            if src == 10433:  # E1B
                type_ = 0
            elif src == 10499:  # E5b
                type_ = 2
            else:
                return -1

            sat = prn2sat(uGNSS.GAL, prn)
            msg = bytearray(20)
            copy_buff(buff, msg, k*8, 2, 112)
            copy_buff(buff, msg, (k+14)*8, 122, 16)

            if self.flg_galinav:
                self.fh_galinav.write(
                    f"{self.week:4d}\t{int(self.tow):6d}\t{prn:3d}\t"
                    f"{type_:1d}\t{30:3d}\t{bytes(buff[k:k+16]).hex()}\n")

            if self.flg_rnxnav:
                eph = self.rn.decode_gal_inav(self.week, self.tow,
                                              sat, type_, msg)
                if self.mode_galinav == 0 and eph is not None:
                    self.re.rnx_nav_body(eph, self.fh_rnxnav)

        elif id_ == 1695:  # BDSRAWNAVSUBFRAME
            if uGNSS.BDS not in self.sys_t:
                return 0

            k = len_h
            ch, prn, src, sid = _ST_4I.unpack_from(buff, k)
            k += 16

            sat = prn2sat(uGNSS.BDS, prn)

            msg = bytearray(40)
            ofst = k*8
            for i in range(10):
                sz = 26 if i == 0 else 22
                fmt = 'u'+str(sz)
                d = bs.unpack_from(fmt, buff, ofst)[0]
                ofst += sz
                bs.pack_into(fmt, msg, 30*i, d)

            if self.flg_rnxnav:
                if prn > 5 and prn < 59:
                    eph = self.rn.decode_bds_d1(
                        self.week, self.tow, sat, msg)
                else:
                    eph = self.rn.decode_bds_d2(
                        self.week, self.tow, sat, msg)

                if eph is not None:
                    self.re.rnx_nav_body(eph, self.fh_rnxnav)

        elif id_ == 1696:  # BDS Eph
            if self.flg_rnxnav and uGNSS.BDS in self.sys_t:
                eph = self.decode_bdsephem(buff, len_h)
                if eph is not None:
                    self.re.rnx_nav_body(eph, self.fh_rnxnav)

        elif id_ == 2105:  # NAVICRAWSUBFRAME
            if uGNSS.IRN not in self.sys_t:
                return 0

            if self.flg_rnxnav:
                k = len_h
                ch, prn, sid = _ST_3I.unpack_from(buff, k)
                k += 12
                sat = prn2sat(uGNSS.IRN, prn)
                msg = bytearray(buff[k:k+33])

                eph = self.rn.decode_irn_lnav(self.week, self.tow, sat, msg)
                if eph is not None:
                    self.re.rnx_nav_body(eph, self.fh_rnxnav)

        elif id_ == 2185:  # RAWSBASFRAME2
            if not self.flg_sbas and not self.flg_rnxnav:
                return 0

            if timediff(self.time, self.time_p) > 0:
                self.sbas_frm = {}

            self.time_p = self.time
            k = len_h
            prn, ch, src, pre, _, frm = _ST_SBAS2.unpack_from(buff, k)
            k += 16

            itype = 0 if src == 1 else 1  # 0:L1, 1:L5

            if prn not in self.sbas_frm:
                self.sbas_frm[prn] = []
            if itype not in self.sbas_frm[prn]:
                self.sbas_frm[prn].append(itype)

            msg = bytearray(32)
            msg[:29] = buff[k:k+29]

            if self.flg_sbas:
                self.output_sbas(prn, msg, self.fh_sbas, itype)

            if self.flg_rnxnav and itype == 0:
                sat = prn2sat(uGNSS.SBS, prn)
                seph = self.rn.decode_sbs_l1(self.week, self.tow, sat, msg)
                if seph is not None:
                    self.re.rnx_snav_body(seph, self.fh_rnxnav)

        elif id_ == 2261:  # QZSSCNAVRAWMESSAGE
            if uGNSS.QZS not in self.sys_t:
                return 0

            if self.flg_rnxnav or self.flg_qzscnav:
                k = len_h
                ch, prn, src, id_ = _ST_4I.unpack_from(buff, k)
                k += 16
                self.decode_gps_cnav(buff, uGNSS.QZS, prn, src, k)

        elif id_ == 2239:  # GALCNAVRAWPAGE
            if uGNSS.GAL not in self.sys_t:
                return 0

            if self.flg_gale6:
                k = len_h
                ch, prn, id_, page = _ST_2I2H.unpack_from(buff, k)
                k += 12
                self.fh_gale6.write(
                    f"{self.week:4d}\t{int(self.tow):6d}\t{prn:3d}\t"
                    f"{58:3d}\t{bytes(buff[k:k+58]).hex()}\n")

        elif id_ == 2262:  # GPSCNAVRAWMESSAGE
            if uGNSS.GPS not in self.sys_t:
                return 0

            if self.flg_rnxnav or self.flg_gpscnav:
                k = len_h
                ch, prn, src, id_ = _ST_4I.unpack_from(buff, k)
                k += 16
                self.decode_gps_cnav(buff, uGNSS.GPS, prn, src, k)

        elif id_ == 2373:  # BDSBCNAV1RAWMESSAGE
            if uGNSS.BDS not in self.sys_t:
                return 0

            if self.flg_rnxnav:
                k = len_h
                ch, prn, page = _ST_3I.unpack_from(buff, k)
                k += 12
                msg = bytearray(228)

                copy_buff(buff, msg, k*8, 608+264, 8)  # SF1
                k += 2
                copy_buff(buff, msg, k*8, 0, 576)  # SF2
                k += 72
                copy_buff(buff, msg, k*8, 608, 240)  # SF3

                sat = prn2sat(uGNSS.BDS, prn)
                eph = self.rn.decode_bds_b1c(self.week, self.tow, sat, msg)
                if eph is not None:
                    self.re.rnx_nav_body(eph, self.fh_rnxnav)

        elif id_ == 2374:  # BDSBCNAV2RAWMESSAGE
            if uGNSS.BDS not in self.sys_t:
                return 0

            if self.flg_rnxnav:
                k = len_h
                ch, prn, page = _ST_3I.unpack_from(buff, k)
                k += 12
                msg = bytearray(36)

                pre = bs.unpack_from('u24', buff, k*8)[0]
                if pre != 0xe24de8:  # preamble
                    return -1
                k += 3
                copy_buff(buff, msg, k*8, 0, 264)

                sat = prn2sat(uGNSS.BDS, prn)
                eph = self.rn.decode_bds_b2a(self.week, self.tow, sat, msg)
                if eph is not None:
                    self.re.rnx_nav_body(eph, self.fh_rnxnav)

        elif id_ == 2411:  # BDSBCNAV3RAWMESSAGE
            if uGNSS.BDS not in self.sys_t:
                return 0

            if self.flg_rnxnav:
                k = len_h
                ch, prn, page = _ST_3I.unpack_from(buff, k)
                k += 12
                msg = bytearray(62)

                pre = bs.unpack_from('u16', buff, k*8)[0]
                if pre != 0xeb90:  # preamble
                    return -1
                k += 2
                copy_buff(buff, msg, k*8, 0, 462)

                sat = prn2sat(uGNSS.BDS, prn)
                eph = self.rn.decode_bds_b2b(self.week, self.tow, sat, msg)
                if eph is not None:
                    self.re.rnx_nav_body(eph, self.fh_rnxnav)
        else:
            if self.monlevel > 0:
                print(f"missing {id_}")

        return 0


def decode(f, opt, args):

    print("Decoding {}".format(f))

    bdir, fname = os.path.split(f)

    prefix = fname.removesuffix('.nvr')
    prefix = str(Path(bdir) / prefix) if bdir else prefix
    novdec = nov(opt, prefix=prefix, gnss_t=args.gnss)
    novdec.monlevel = 1
    novdec.skip_crc = getattr(args, 'skip_crc', False)
    nep = 0
    nep_max = 0

    if fname.startswith('nov'):
        novdec.re.anttype = "JAVRINGANT_DM   JVDM"
        novdec.re.rectype = "NOVATEL OEM 719     "
    else:
        novdec.re.anttype = args.antenna
        novdec.re.rectype = args.receiver

    path = str(Path(bdir) / fname) if bdir else fname
    blen = os.path.getsize(path)
    with open(path, 'rb') as f:
        msg = f.read(blen)
        mv = memoryview(msg)
        find = msg.find
        unpack_hdr = _ST_HDR_SYNC.unpack_from
        unpack_u32 = _ST_U32.unpack_from
        crc32_fn = zlib.crc32
        skip_crc = novdec.skip_crc
        mon = novdec.monlevel
        dec = novdec.decode
        k = 0
        while True:
            k = find(b'\xaa\x44\x12', k)
            if k < 0 or k + 28 > blen:
                break
            hlen, msgid, mtype, port, mlen = unpack_hdr(msg, k+3)
            plen = hlen + mlen
            if hlen < 28 or k + plen + 4 > blen:
                k += 3
                continue

            if not skip_crc:
                crc_ = unpack_u32(msg, k+plen)[0]
                if (crc32_fn(mv[k:k+plen], 0xffffffff) ^ 0xffffffff) != crc_:
                    if mon > 0:
                        print("checksum error.")
                    k += 3
                    continue

            dec(mv[k:k+plen], plen)
            k += plen+4

            nep += 1
            if nep_max > 0 and nep >= nep_max:
                break

    novdec.file_close()


def main():

    # Parse command line arguments
    #
    parser = argparse.ArgumentParser(description="Novatel OEM converter")

    # Input file and folder
    #
    parser.add_argument(
        "inpFileName", help="Input OEM file(s) (wildcards allowed)")

    parser.add_argument("--receiver", default='unknown',
                        help="Receiver type [unknown]")
    parser.add_argument("--antenna", default='unknown',
                        help="Antenna type [unknown]")

    parser.add_argument("-g", "--gnss", default='GRECIJ',
                        help="GNSS [GRECIJ]")

    parser.add_argument("-j", "--jobs", default=int(mp.cpu_count() / 2),
                        type=int, help='Max. number of parallel processes')

    parser.add_argument("--no-nav", action='store_true',
                        help="Skip navigation/raw message decoding (RINEX obs only)")

    parser.add_argument("--skip-crc", action='store_true',
                        help="Skip CRC32 checksum verification for faster decoding")

    # Retrieve all command line arguments
    #
    args = parser.parse_args()

    opt = rcvOpt()

    opt.flg_rnxobs = True
    opt.flg_rnxnav = not args.no_nav

    opt.flg_gpslnav = False
    opt.flg_gpscnav = False

    opt.flg_qzsl6 = False
    opt.flg_qzslnav = False
    opt.flg_qzscnav = False
    opt.flg_qzsl1s = False

    opt.flg_gale6 = not args.no_nav
    opt.flg_galinav = False
    opt.flg_galfnav = False

    opt.flg_bdsb1c = False
    opt.flg_bdsb2a = False
    opt.flg_bdsb2b = False
    opt.flg_bdsd12 = False

    opt.flg_gloca = False

    opt.flg_irnnav = False
    opt.flg_sbas = not args.no_nav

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
