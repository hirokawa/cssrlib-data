#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Septentrio Receiver SBF messages decoder

 [1] mosaic-X5 Reference Guide, Applicable to version 4.15.0
     of the Firmware, July, 2025

 [2] mosaic-G5 Reference Guide, Applicable to version 1.0.1
     of the Firmware, Novemrber, 2025

 [3] PolaRX5 Reference Guide, Applicable to version 5.7.0
     of the Firmware, December, 2025

@author Rui Hirokawa
"""

import argparse
import binascii
from glob import glob
import numpy as np
import struct as st
import bitstruct.c as bs
import multiprocessing as mp
import os
from pathlib import Path

from cssrlib.gnss import uGNSS, uTYP, prn2sat, Eph, Obs, rSigRnx, gpst2time
from cssrlib.gnss import rCST, pos2ecef
from cssrlib.rawnav import rcvDec, rcvOpt

_ST_HDR = st.Struct('<HHH')
_ST_HEAD = st.Struct('<LHB')
_ST_ME_HDR = st.Struct('<LHBBBBBB')
_ST_SB1 = st.Struct('<BBBBLlHbBHBB')
_ST_SB2 = st.Struct('<BBBBbBHHH')
_ST_NAV_SUB = st.Struct('<BBBBB')
_SWAP_ST = {n: (st.Struct(f'<{n}L'), st.Struct(f'>{n}L'))
            for n in (3, 8, 10, 16, 57, 63)}


def _swap_u32(buff, offset, n):
    st_in, st_out = _SWAP_ST[n]
    return st_out.pack(*st_in.unpack_from(buff, offset))


_OFST1_LUT = tuple(
    (((v >> 3) - 32 if (v & 0x80) else (v >> 3)),
     ((v & 0x07) - 8 if (v & 0x04) else (v & 0x07)))
    for v in range(256)
)


def _svid2prn_raw(svid):
    if svid == 0:
        return uGNSS.NONE, 0
    if svid <= 37:  # G1-G37
        return uGNSS.GPS, svid
    if svid <= 61:  # R1-R24
        return uGNSS.GLO, svid - 37
    if svid == 62:  # GLONASS, unknown slot
        return uGNSS.GLO, 0
    if svid <= 68:  # R25-R30
        return uGNSS.GLO, svid - 38
    if svid <= 70:  # reserved (69-70)
        return uGNSS.NONE, 0
    if svid <= 106:  # E1-E36
        return uGNSS.GAL, svid - 70
    if svid <= 119:  # L-Band(MSS)
        return uGNSS.NONE, 0
    if svid <= 140:  # S120-S140
        return uGNSS.SBS, svid
    if svid <= 180:  # C1-C40
        return uGNSS.BDS, svid - 140
    if svid <= 190:  # J1-J10
        return uGNSS.QZS, svid - 180 + 192
    if svid <= 197:  # I1-I7
        return uGNSS.IRN, svid - 190
    if svid <= 215:  # S141-S158
        return uGNSS.SBS, svid - 57
    if svid <= 222:  # I8-I14
        return uGNSS.IRN, svid - 208
    if svid <= 245:  # C41-C63
        return uGNSS.BDS, svid - 182
    return uGNSS.NONE, 0


def _build_svid_lut():
    lut = []
    for svid in range(256):
        sys, prn = _svid2prn_raw(svid)
        sat = prn2sat(sys, prn) if sys != uGNSS.NONE else 0
        lut.append((sys, prn, sat))
    return tuple(lut)


_SVID_LUT = _build_svid_lut()


class sbf(rcvDec):
    """ class for Septentrio Binary Format (SBF) decoder """
    tow = -1
    week = -1

    def __init__(self, opt=None, prefix='', gnss_t='GECJ'):
        super().__init__(opt, prefix, gnss_t)

        self.sig_t = {
            0: {uTYP.C: rSigRnx('GC1C'), uTYP.L: rSigRnx('GL1C'),
                uTYP.D: rSigRnx('GD1C'), uTYP.S: rSigRnx('GS1C')},
            1: {uTYP.C: rSigRnx('GC1W'), uTYP.L: rSigRnx('GL1W'),
                uTYP.D: rSigRnx('GD1W'), uTYP.S: rSigRnx('GS1W')},
            2: {uTYP.C: rSigRnx('GC2W'), uTYP.L: rSigRnx('GL2W'),
                uTYP.D: rSigRnx('GD2W'), uTYP.S: rSigRnx('GS2W')},
            3: {uTYP.C: rSigRnx('GC2L'), uTYP.L: rSigRnx('GL2L'),
                uTYP.D: rSigRnx('GD2L'), uTYP.S: rSigRnx('GS2L')},
            4: {uTYP.C: rSigRnx('GC5Q'), uTYP.L: rSigRnx('GL5Q'),
                uTYP.D: rSigRnx('GD5Q'), uTYP.S: rSigRnx('GS5Q')},
            5: {uTYP.C: rSigRnx('GC1L'), uTYP.L: rSigRnx('GL1L'),
                uTYP.D: rSigRnx('GD1L'), uTYP.S: rSigRnx('GS1L')},
            6: {uTYP.C: rSigRnx('JC1C'), uTYP.L: rSigRnx('JL1C'),
                uTYP.D: rSigRnx('JD1C'), uTYP.S: rSigRnx('JS1C')},
            7: {uTYP.C: rSigRnx('JC2L'), uTYP.L: rSigRnx('JL2L'),
                uTYP.D: rSigRnx('JD2L'), uTYP.S: rSigRnx('JS2L')},
            8: {uTYP.C: rSigRnx('RC1C'), uTYP.L: rSigRnx('RL1C'),
                uTYP.D: rSigRnx('RD1C'), uTYP.S: rSigRnx('RS1C')},
            9: {uTYP.C: rSigRnx('RC1P'), uTYP.L: rSigRnx('RL1P'),
                uTYP.D: rSigRnx('RD1P'), uTYP.S: rSigRnx('RS1P')},
            10: {uTYP.C: rSigRnx('RC2P'), uTYP.L: rSigRnx('RL2P'),
                 uTYP.D: rSigRnx('RD2P'), uTYP.S: rSigRnx('RS2P')},
            11: {uTYP.C: rSigRnx('RC2C'), uTYP.L: rSigRnx('RL2C'),
                 uTYP.D: rSigRnx('RD2C'), uTYP.S: rSigRnx('RS2C')},
            12: {uTYP.C: rSigRnx('RC3Q'), uTYP.L: rSigRnx('RL3Q'),
                 uTYP.D: rSigRnx('RD3Q'), uTYP.S: rSigRnx('RS3Q')},
            13: {uTYP.C: rSigRnx('CC1P'), uTYP.L: rSigRnx('CL1P'),
                 uTYP.D: rSigRnx('CD1P'), uTYP.S: rSigRnx('CS1P')},
            14: {uTYP.C: rSigRnx('CC5P'), uTYP.L: rSigRnx('CL5P'),
                 uTYP.D: rSigRnx('CD5P'), uTYP.S: rSigRnx('CS5P')},
            15: {uTYP.C: rSigRnx('IC5A'), uTYP.L: rSigRnx('IL5A'),
                 uTYP.D: rSigRnx('ID5A'), uTYP.S: rSigRnx('IS5A')},
            17: {uTYP.C: rSigRnx('EC1C'), uTYP.L: rSigRnx('EL1C'),
                 uTYP.D: rSigRnx('ED1C'), uTYP.S: rSigRnx('ES1C')},
            19: {uTYP.C: rSigRnx('EC6C'), uTYP.L: rSigRnx('EL6C'),
                 uTYP.D: rSigRnx('ED6C'), uTYP.S: rSigRnx('ES6C')},
            20: {uTYP.C: rSigRnx('EC5Q'), uTYP.L: rSigRnx('EL5Q'),
                 uTYP.D: rSigRnx('ED5Q'), uTYP.S: rSigRnx('ES5Q')},
            21: {uTYP.C: rSigRnx('EC7Q'), uTYP.L: rSigRnx('EL7Q'),
                 uTYP.D: rSigRnx('ED7Q'), uTYP.S: rSigRnx('ES7Q')},
            22: {uTYP.C: rSigRnx('EC8Q'), uTYP.L: rSigRnx('EL8Q'),
                 uTYP.D: rSigRnx('ED8Q'), uTYP.S: rSigRnx('ES8Q')},
            24: {uTYP.C: rSigRnx('SC1C'), uTYP.L: rSigRnx('SL1C'),
                 uTYP.D: rSigRnx('SD1C'), uTYP.S: rSigRnx('SS1C')},
            25: {uTYP.C: rSigRnx('SC5I'), uTYP.L: rSigRnx('SL5I'),
                 uTYP.D: rSigRnx('SD5I'), uTYP.S: rSigRnx('SS5I')},
            26: {uTYP.C: rSigRnx('JC5Q'), uTYP.L: rSigRnx('JL5Q'),
                 uTYP.D: rSigRnx('JD5Q'), uTYP.S: rSigRnx('JS5Q')},
            27: {uTYP.C: rSigRnx('JC6Z'), uTYP.L: rSigRnx('JL6Z'),
                 uTYP.D: rSigRnx('JD6Z'), uTYP.S: rSigRnx('JS6Z')},
            28: {uTYP.C: rSigRnx('CC2I'), uTYP.L: rSigRnx('CL2I'),
                 uTYP.D: rSigRnx('CD2I'), uTYP.S: rSigRnx('CS2I')},
            29: {uTYP.C: rSigRnx('CC7I'), uTYP.L: rSigRnx('CL7I'),
                 uTYP.D: rSigRnx('CD7I'), uTYP.S: rSigRnx('CS7I')},
            30: {uTYP.C: rSigRnx('CC6I'), uTYP.L: rSigRnx('CL6I'),
                 uTYP.D: rSigRnx('CD6I'), uTYP.S: rSigRnx('CS6I')},
            32: {uTYP.C: rSigRnx('JC1L'), uTYP.L: rSigRnx('JL1L'),
                 uTYP.D: rSigRnx('JD1L'), uTYP.S: rSigRnx('JS1L')},
            33: {uTYP.C: rSigRnx('JC1Z'), uTYP.L: rSigRnx('JL1Z'),
                 uTYP.D: rSigRnx('JD1Z'), uTYP.S: rSigRnx('JS1Z')},
            34: {uTYP.C: rSigRnx('CC7D'), uTYP.L: rSigRnx('CL7D'),
                 uTYP.D: rSigRnx('CD7D'), uTYP.S: rSigRnx('CS7D')},
            37: {uTYP.C: rSigRnx('IC1P'), uTYP.L: rSigRnx('IL1P'),
                 uTYP.D: rSigRnx('ID1P'), uTYP.S: rSigRnx('IS1P')},
            38: {uTYP.C: rSigRnx('JC1E'), uTYP.L: rSigRnx('JL1E'),
                 uTYP.D: rSigRnx('JD1E'), uTYP.S: rSigRnx('JS1E')},
            39: {uTYP.C: rSigRnx('JC5P'), uTYP.L: rSigRnx('JL5P'),
                 uTYP.D: rSigRnx('JD5P'), uTYP.S: rSigRnx('JS5P')},
        }

        self.skip_crc = False
        self.nsig_max = max(
            (len(self.sig_tab[s][uTYP.L]) for s in self.sig_tab), default=0)

        jl1e_sig = rSigRnx('JL1E')
        self.sig_info = {}
        self.glo_freq = {}
        for sig, sig_dict in self.sig_t.items():
            code = sig_dict[uTYP.L]
            idx1_map = {}
            idx2_map = {}
            for sys_, d_sys in self.sig_tab.items():
                lst = d_sys[code.typ]
                if code in lst:
                    idx2 = lst.index(code)
                    idx2_map[sys_] = idx2
                    idx1_map[sys_] = 0 if code == jl1e_sig else idx2
            is_glo_fdma = sig in (8, 9, 10, 11)
            if is_glo_fdma:
                for ch in range(-7, 25):
                    f_ = code.frequency(ch)
                    self.glo_freq[(sig, ch)] = (f_, rCST.CLIGHT / f_)
                freq, lam = 0.0, 0.0
            else:
                freq = code.frequency(0)
                lam = rCST.CLIGHT / freq if freq > 0.0 else 0.0
            cn0_ofst = 0.0 if sig in (1, 2) else 10.0
            self.sig_info[sig] = (code, idx1_map, idx2_map, freq, lam,
                                  cn0_ofst, is_glo_fdma)

    def sync(self, buff, k):
        return buff[k] == 0x24 and buff[k+1] == 0x40

    def msg_len(self, msg, k):
        return st.unpack_from('<H', msg, k+6)[0]

    def check_crc(self, msg, k):
        crc_, id_, len_ = _ST_HDR.unpack_from(msg, k+2)
        if len_ < 8 or (len_ & 3) != 0 or k + len_ > len(msg):
            return False
        crc = binascii.crc_hqx(memoryview(msg)[k+4:k+len_], 0)
        if crc_ != crc:
            if self.monlevel > 0:
                print(f"checksum error: id={id_}.")
            return False
        return True

    def svid2prn(self, svid):
        return _SVID_LUT[svid][:2]

    def decode_head(self, buff, k, sysref=None):
        tow, wn, svid = _ST_HEAD.unpack_from(buff, k)
        if sysref is None:
            sys, prn = _SVID_LUT[svid][:2]
        else:
            sys = sysref
            prn = svid
        self.tow = tow*1e-3
        self.week = wn
        return sys, prn

    def decode_obs(self, buff, k=8):
        obs = Obs()
        obs.sig = self.sig_tab

        nsig_max = self.nsig_max
        self.nsig[uTYP.C] = nsig_max
        self.nsig[uTYP.L] = nsig_max
        self.nsig[uTYP.D] = nsig_max
        self.nsig[uTYP.S] = nsig_max

        tow, wn, nb1, sb1len, sb2len, flags, clkjump, _ = \
            _ST_ME_HDR.unpack_from(buff, k)
        obs.time = gpst2time(wn, tow*1e-3)

        k += 12
        self.tow = tow*1e-3
        self.week = wn

        P = np.zeros((nb1, nsig_max), dtype=np.float64)
        L = np.zeros((nb1, nsig_max), dtype=np.float64)
        D = np.zeros((nb1, nsig_max), dtype=np.float64)
        S = np.zeros((nb1, nsig_max), dtype=np.float64)
        lli_arr = np.zeros((nb1, nsig_max), dtype=np.int32)
        sat_list = []

        svid_lut = _SVID_LUT
        ofst1_lut = _OFST1_LUT
        sig_tab = self.sig_tab
        sig_info = self.sig_info
        glo_freq = self.glo_freq
        clight = rCST.CLIGHT
        mon = self.monlevel
        unpack_sb1 = _ST_SB1.unpack_from
        unpack_sb2 = _ST_SB2.unpack_from

        row = 0
        for _ in range(nb1):
            ch, typ, svid, misc, P0, dop, cp0, cp1, cn0, lock, info, nb2 = \
                unpack_sb1(buff, k)
            k += sb1len

            sys, prn, sat = svid_lut[svid]
            if sys not in sig_tab:
                k += nb2*sb2len
                continue

            sig = typ & 0x1f
            if sig == 31:
                sig = (info >> 3) + 32

            if sig not in sig_info:
                if mon > 1:
                    print("skip sig={:}".format(sig))
                k += nb2*sb2len
                continue

            ch = (info >> 3) - 8 if sig in (8, 9, 10, 11) else 0
            code, idx1_map, _, freq1, lam1, cn0_ofst, is_glo_fdma = \
                sig_info[sig]
            if is_glo_fdma:
                gf = glo_freq.get((sig, ch))
                if gf is not None:
                    freq1, lam1 = gf
                else:
                    freq1 = code.frequency(ch)
                    lam1 = clight/freq1

            P1 = ((misc & 0x0f)*4294967.296 + P0*1e-3
                  if ((misc & 0x0f) != 0 or P0 != 0) else 0.0)
            D1 = dop*1e-4 if dop != -2147483648 else 0.0

            if P1 != 0.0 and freq1 > 0.0 and lock != 65535 and \
                    (cp1 != -128 or cp0 != 0):
                L1 = P1/lam1 + (cp1*65.536 + cp0*1e-3)
                lli = 2 if (info & 4) != 0 else 0
            else:
                L1 = 0.0
                lli = 0

            S1 = cn0*0.25 + cn0_ofst if cn0 != 255 else 0.0

            idx = idx1_map.get(sys)
            if idx is not None:
                P[row, idx] = P1
                L[row, idx] = L1
                D[row, idx] = D1
                lli_arr[row, idx] = lli
                S[row, idx] = S1
                if mon >= 2:
                    print("{:6d} {:3d} {:} {:14.3f} {:14.3f} {:10.3f} {:4.2f}".
                          format(int(self.tow), prn, code, P1, L1, D1, S1))
            elif mon > 1:
                print(f"skip code={code} for sys={sys}")

            for _ in range(nb2):
                typ, ltime, cn0, ofst1, cp1, info, cofst0, cp0, dop0 = \
                    unpack_sb2(buff, k)
                k += sb2len

                sig = typ & 0x1f
                if sig == 31:
                    sig = (info >> 3) + 32

                if sig not in sig_info:
                    if mon > 1:
                        print("skip sig={:}".format(sig))
                    continue

                code, _, idx2_map, freq2, lam2, cn0_ofst, is_glo_fdma = \
                    sig_info[sig]
                idx = idx2_map.get(sys)
                if idx is None:
                    if mon > 1:
                        print("skip code={:}".format(code))
                    continue

                if is_glo_fdma:
                    gf = glo_freq.get((sig, ch))
                    if gf is not None:
                        freq2, lam2 = gf
                    else:
                        freq2 = code.frequency(ch)
                        lam2 = clight/freq2

                dofst1, cofst1 = ofst1_lut[ofst1]

                P2 = (P1 + cofst1*65.536 + cofst0*1e-3
                      if (P1 != 0.0 and (cofst1 != -4 or cofst0 != 0))
                      else 0.0)
                L2 = (P2/lam2 + cp1*65.536 + cp0*1e-3
                      if (P2 != 0.0 and freq2 > 0.0 and ltime != 255 and
                          (cp1 != -128 or cp0 != 0))
                      else 0.0)
                lli = 2 if (ltime != 255 and (info & 4) != 0) else 0
                D2 = (D1*(lam1/lam2) + dofst1*6.5536 + dop0*1e-4
                      if (D1 != 0.0 and freq1 > 0.0 and freq2 > 0.0 and
                          (dofst1 != -16 or dop0 != 0))
                      else 0.0)
                S2 = cn0*0.25 + cn0_ofst if cn0 != 255 else 0.0

                P[row, idx] = P2
                L[row, idx] = L2
                D[row, idx] = D2
                lli_arr[row, idx] = lli
                S[row, idx] = S2

                if mon >= 2:
                    print("{:6d} {:3d} {:} {:14.3f} {:14.3f} {:10.3f} {:4.2f}".
                          format(int(self.tow), prn, code, P2, L2, D2, S2))

            sat_list.append(sat)
            row += 1

        obs.P = P[:row]
        obs.L = L[:row]
        obs.D = D[:row]
        obs.S = S[:row]
        obs.lli = lli_arr[:row]
        obs.sat = np.array(sat_list, dtype=np.int32)

        obs.sort()

        return obs

    def decode_gpsnav(self, buff, k=8):
        sys, prn = self.decode_head(buff, k)
        sat = prn2sat(sys, prn)
        k += 8
        eph = Eph(sat)
        eph.week, eph.l2p, ura, eph.svh, l2data = st.unpack_from(
            '<HBBBB', buff, k)
        k += 6
        eph.iodc, eph.iode, iode3, eph.fit = st.unpack_from('<HBBB', buff, k)
        k += 6
        eph.tgd, toc, eph.af2, eph.af1, eph.af0 = st.unpack_from(
            '<fLfff', buff, k)
        k += 20
        eph.crs, deln, M0, eph.cuc, eph.e, eph.cus = st.unpack_from(
            '<ffdfdf', buff, k)
        k += 32
        eph.deln = deln*rCST.SC2RAD
        eph.M0 = M0*rCST.SC2RAD
        sqrta, eph.toes, eph.cic, OMG0, eph.cis, i0 = st.unpack_from(
            '<dLfdfd', buff, k)
        k += 36
        eph.OMG0 = OMG0*rCST.SC2RAD
        eph.i0 = i0*rCST.SC2RAD

        eph.crc, omg, OMGd, idot, wn_c, wn_e = st.unpack_from(
            '<fdffHH', buff, k)
        k += 28
        eph.omg = omg*rCST.SC2RAD
        eph.OMGd = OMGd*rCST.SC2RAD
        eph.idot = idot*rCST.SC2RAD

        eph.week += (self.week // 1024)*1024
        wn_c += (self.week // 1024)*1024
        wn_e += (self.week // 1024)*1024
        eph.A = sqrta*sqrta
        eph.toc = gpst2time(wn_c, toc)
        eph.toe = gpst2time(wn_e, eph.toes)
        eph.tot = gpst2time(self.week, self.tow)
        eph.mode = 0
        eph.sva = self.rn.urai2sva(ura)

        return eph

    def decode_galnav(self, buff, k=8):
        sys, prn = self.decode_head(buff, k)
        sat = prn2sat(sys, prn)
        k += 7
        eph = Eph(sat)
        src, sqrta, M0, e, i0, omg, OMG0, OMGd, idot, deln = st.unpack_from(
            '<Bddddddfff', buff, k)
        k += 61
        if src != 2:  # decode I/NAV only
            return None

        eph.M0 = M0*rCST.SC2RAD
        eph.e = e
        eph.i0 = i0*rCST.SC2RAD
        eph.omg = omg*rCST.SC2RAD
        eph.OMG0 = OMG0*rCST.SC2RAD
        eph.OMGd = OMGd*rCST.SC2RAD
        eph.idot = idot*rCST.SC2RAD
        eph.deln = deln*rCST.SC2RAD

        eph.cuc, eph.cus, eph.crc, eph.crs, eph.cic, eph.cis, eph.toes, toc = \
            st.unpack_from('<ffffffLL', buff, k)
        k += 32

        eph.af2, eph.af1, eph.af0, wn_e, wn_c, iodnav, svh = \
            st.unpack_from('<ffdHHHH', buff, k)
        k += 25
        sisa_f, sisa_i, _, eph.tgd, eph.tgd_b, _, cnavenc = \
            st.unpack_from('<BBBfffB', buff, k)
        k += 16

        eph.iode = iodnav
        eph.iodc = iodnav
        eph.week = wn_c
        eph.A = sqrta*sqrta
        eph.toc = gpst2time(wn_c, toc)
        eph.toe = gpst2time(wn_e, eph.toes)
        eph.tot = gpst2time(self.week, self.tow)
        eph.mode = 0
        eph.sva = self.rn.sisa2sva(sisa_i)

        eph.code = (1 << 9) | (1 << 2) | 1

        if svh & 1:
            e1b_dvs = (svh >> 1) & 0x1
            e1b_hs = (svh >> 2) & 0x3
        else:
            e1b_dvs, e1b_hs = 0, 0
        if (svh >> 4) & 1:
            e5b_dvs = (svh >> 5) & 0x1
            e5b_hs = (svh >> 6) & 0x3
        else:
            e5b_dvs, e5b_hs = 0, 0
        if (svh >> 8) & 1:
            e5a_dvs = (svh >> 9) & 0x1
            e5a_hs = (svh >> 10) & 0x3
        else:
            e5a_dvs, e5a_hs = 0, 0

        eph.svh = (e5b_hs << 7) | (e5b_dvs << 6) | (e1b_hs << 1) | (e1b_dvs)
        eph.svh |= (e5a_hs << 4) | (e5a_dvs << 3)

        return eph

    def decode(self, buff, len_, sys=[], prn=[]):
        k = 2
        _, id_, _ = _ST_HDR.unpack_from(buff, k)
        k += 6
        blk_num = id_ & 0x1fff
        blk_rev = (id_ >> 13) & 0x7
        if self.monlevel > 1 and blk_num not in \
           (4002, 4004, 4006, 4007, 4017, 4018, 4019, 4020, 4021, 4022, 4023,
            4024, 4026, 4027, 4036, 4047, 4066, 4067, 4068, 4069, 4081, 4093,
            4095, 4218, 4219, 4227, 4228, 4242, 4246, 4262, 4270, 4271, 5891,
            5894, 5896):
            print("block_num = {:d} rev={:d} len={:d}".format(
                blk_num, blk_rev, len_))

        if blk_num == 4002:  # GAL Decoded Message
            if self.mode_galinav != 1 or not self.flg_rnxnav:
                return 0
            eph = self.decode_galnav(buff, k)
            if eph is not None:
                self.re.rnx_nav_body(eph, self.fh_rnxnav)

        elif blk_num in (4006, 4007):  # PVT
            tow, wn, mode, err = st.unpack_from('<LHBB', buff, k)
            k += 8
            self.tow = tow*1e-3
            self.week = wn
            x, y, z, und, vx, vy, vz = st.unpack_from('<dddffff', buff, k)
            k += 40
            cog, cb, cd, tsys, datum, nrsv = st.unpack_from('<fdfBBB', buff, k)
            k += 19
            cinfo, refid, age, info, alert, nbase = st.unpack_from(
                '<BHHLBB', buff, k)
            k += 11
            ppp, latency, pacc, vacc, misc = st.unpack_from(
                '<HHHHB', buff, k)
            k += 9
            if blk_num == 4006:
                self.re.pos = np.array([x, y, z])
            else:
                self.re.pos = pos2ecef([x, y, z])

        elif blk_num in (4017, 4066):  # GPSRawCA, QZSRawCA
            if (blk_num == 4017 and (uGNSS.GPS not in self.sys_t or
                (not self.flg_gpslnav and not self.flg_rnxnav))) or \
               (blk_num == 4066 and (uGNSS.QZS not in self.sys_t or
                (not self.flg_qzslnav and not self.flg_rnxnav))):
                return 0

            sys, prn = self.decode_head(buff, k)
            sat = prn2sat(sys, prn)
            k += 7
            crcpass, _, src, _, ch = _ST_NAV_SUB.unpack_from(buff, k)
            k += 5

            if crcpass != 1:
                if self.monlevel > 2:
                    print("crc error in GPSRawCA/QZSRawCA " +
                          "{:6d}\t{:2d}\t{:1d}\t{:2d}".
                          format(int(self.tow), prn, crcpass, src))
                return -1

            msg = _swap_u32(buff, k, 10)

            if (sys == uGNSS.GPS and self.flg_gpslnav) or \
               (sys == uGNSS.QZS and self.flg_qzslnav):
                blen = (300+7)//8
                self.fh_gpslnav.write(
                    f"{self.week:4d}\t{int(self.tow):6d}\t{prn:3d}\t"
                    f"{blen:3d}\t{msg[:blen].hex()}\n")

            if self.flg_rnxnav:
                eph = self.rn.decode_gps_lnav(self.week, self.tow, sat, msg)
                if eph is not None:
                    self.re.rnx_nav_body(eph, self.fh_rnxnav)

        elif blk_num in (4018, 4019, 4067, 4068):  # GPSRawL2C/L5, QZSRawL2C/L5
            if (blk_num in (4018, 4019) and (uGNSS.GPS not in self.sys_t or
                (not self.flg_gpscnav and not self.flg_rnxnav))) or \
               (blk_num in (4067, 4068) and (uGNSS.QZS not in self.sys_t or
                (not self.flg_qzscnav and not self.flg_rnxnav))):
                return 0

            sys, prn = self.decode_head(buff, k)
            k += 7
            crcpass, cnt, src, freq, ch = _ST_NAV_SUB.unpack_from(buff, k)
            k += 5

            if crcpass != 1:
                if self.monlevel > 2:
                    print("crc error in GPSRawL2C/L5, QZSRawL2C/L5 " +
                          "{:6d}\t{:2d}\t{:1d}\t{:1d}\t{:2d}".
                          format(int(self.tow), prn, crcpass, cnt, src))
                return -1

            type_ = 3 if blk_num in (4018, 4067) else 4
            msg = _swap_u32(buff, k, 10)

            if (sys == uGNSS.GPS and self.flg_gpscnav) or \
               (sys == uGNSS.QZS and self.flg_qzscnav):
                blen = (300+7)//8
                self.fh_gpscnav.write(
                    f"{self.week:4d}\t{int(self.tow):6d}\t{prn:3d}\t"
                    f"{type_:1d}\t{blen:3d}\t{msg[:blen].hex()}\n")

            if self.flg_rnxnav:
                sat = prn2sat(sys, prn)
                eph = self.rn.decode_gps_cnav(
                    self.week, self.tow, sat, msg)
                if eph is not None:
                    self.re.rnx_nav_body(eph, self.fh_rnxnav)

        elif blk_num in (4020, 4021):  # GEORawL1/GEORawL5
            if not self.flg_sbas and not self.flg_rnxnav:
                return 0
            sys, prn = self.decode_head(buff, k)
            k += 7
            crcpass, cnt, src, freq, ch = _ST_NAV_SUB.unpack_from(buff, k)
            k += 5

            if crcpass != 1:
                if self.monlevel > 2:
                    print("crc error in GEORawL1/5 " +
                          "{:6d}\t{:2d}\t{:1d}\t{:1d}\t{:2d}".
                          format(int(self.tow), prn, crcpass, cnt, src))
                return -1

            msg = bytearray(_swap_u32(buff, k, 8))
            itype = src - 24  # 0:L1, 1:L5

            if self.flg_sbas:
                if self.prn_ref > 0 and prn != self.prn_ref:
                    return 0

                self.output_sbas(prn, msg, self.fh_sbas, itype)

            if self.flg_rnxnav:
                if prn < 120 or prn > 158:
                    return 0

                sat = prn2sat(uGNSS.SBS, prn)
                seph = None
                if itype == 0:
                    seph = self.rn.decode_sbs_l1(self.week, self.tow, sat, msg)
                if seph is not None:
                    self.re.rnx_snav_body(seph, self.fh_rnxnav)

        elif blk_num == 4022:  # GalRawFNAV
            if uGNSS.GAL not in self.sys_t or \
                    (not self.flg_galfnav and not self.flg_rnxnav):
                return 0

            sys, prn = self.decode_head(buff, k)
            sat = prn2sat(sys, prn)
            k += 7
            crcpass, cnt, src, freq, ch = _ST_NAV_SUB.unpack_from(buff, k)
            k += 5

            if crcpass != 1:
                if self.monlevel > 2:
                    print("crc error in GALRawFNAV " +
                          "{:6d}\t{:2d}\t{:1d}\t{:1d}\t{:2d}".
                          format(int(self.tow), prn, crcpass, cnt,
                                 src & 0x1f))
                return -1

            msg = _swap_u32(buff, k, 8)

            if self.flg_galfnav:
                if src & 0x1f == 20:  # E5a
                    type_ = 1
                else:
                    return -1

                blen = 32
                self.fh_galfnav.write(
                    f"{self.week:4d}\t{int(self.tow):6d}\t{prn:3d}\t"
                    f"{type_:1d}\t{blen:3d}\t{msg.hex()}\n")

            if self.flg_rnxnav:
                eph = self.rn.decode_gal_fnav(self.week, self.tow, sat, 1, msg)
                if eph is not None:
                    self.re.rnx_nav_body(eph, self.fh_rnxnav)

        elif blk_num == 4023:  # GALRawINAV
            if uGNSS.GAL not in self.sys_t or \
                    (not self.flg_galinav and not self.flg_rnxnav):
                return 0

            sys, prn = self.decode_head(buff, k)
            sat = prn2sat(sys, prn)
            k += 7
            crcpass, cnt, src, freq, ch = _ST_NAV_SUB.unpack_from(buff, k)
            k += 5

            if crcpass != 1:
                if self.monlevel > 1:
                    print("crc error in GALRawINAV " +
                          "{:6d}\t{:2d}\t{:1d}\t{:1d}\t{:2d}".
                          format(int(self.tow), prn, crcpass, cnt,
                                 src & 0x1f))
                return -1

            msg = _swap_u32(buff, k, 8)

            # GALRawINAV is missing tail bit (6) of even page
            # add 6 bits offset for odd page
            msg_ = bytearray(30)
            msg_[0:15] = msg[0:15]  # even page
            for i in range(15):
                msg_[15+i] = ((msg[14+i] << 2) | (msg[15+i] >> 6)) & 0xff

            if self.flg_galinav:
                if src & 0x1f == 17:  # E1B
                    type_ = 0
                elif src & 0x1f == 21:  # E5b
                    type_ = 2
                else:
                    if self.monlevel > 0:
                        print(f"unknown src: {src}")
                    return -1

                blen = 30
                self.fh_galinav.write(
                    f"{self.week:4d}\t{int(self.tow):6d}\t{prn:3d}\t"
                    f"{type_:1d}\t{blen:3d}\t{msg_.hex()}\n")

            if self.flg_rnxnav:
                eph = self.rn.decode_gal_inav(self.week, self.tow,
                                              sat, 2, msg_)
                if self.mode_galinav == 0 and eph is not None:
                    self.re.rnx_nav_body(eph, self.fh_rnxnav)

        elif blk_num == 4024:  # GALRawCNAV
            if uGNSS.GAL not in self.sys_t or not self.flg_gale6:
                return 0

            sys, prn = self.decode_head(buff, k)
            k += 7
            crcpass, cnt, src, freq, ch = _ST_NAV_SUB.unpack_from(buff, k)
            k += 5

            if crcpass != 1:
                if self.monlevel > 2:
                    print("crc error in GALRawCNAV " +
                          "{:6d}\t{:2d}\t{:1d}\t{:1d}\t{:2d}".
                          format(int(self.tow), prn, crcpass, cnt, src))
                return -1

            if src & 0x1f == 19:
                type_ = 6
            else:
                return -1

            blen = (492+7)//8
            msg = _swap_u32(buff, k, 16)
            self.fh_gale6.write(
                f"{self.week:4d}\t{int(self.tow):6d}\t{prn:3d}\t"
                f"{type_:1d}\t{blen:3d}\t{msg.hex()}\n")

        elif blk_num == 4026:  # GLORawCA
            if uGNSS.GLO not in self.sys_t or not self.flg_rnxnav:
                return 0

            sys, prn = self.decode_head(buff, k)
            k += 7
            crcpass, cnt, src, freq, ch = _ST_NAV_SUB.unpack_from(buff, k)
            k += 5
            freq -= 8

            if crcpass != 1:
                if self.monlevel > 2:
                    print("crc error in GLORawCA " +
                          "{:6d}\t{:2d}\t{:1d}\t{:1d}\t{:2d}".
                          format(int(self.tow), prn, crcpass, cnt, src))
                return -1

            msg = _swap_u32(buff, k, 3)

            sat = prn2sat(sys, prn)
            geph = self.rn.decode_glo_fdma(self.week, self.tow,
                                           sat, msg, freq)
            if geph is not None:
                self.re.rnx_gnav_body(geph, self.fh_rnxnav)

        elif blk_num == 4027:  # MeasEpoch
            if not self.flg_rnxobs:
                return 0
            obs = self.decode_obs(buff, k)
            if obs is not None:
                self.re.rnx_obs_header(obs.time, self.fh_rnxobs)
                self.re.rnx_obs_body(obs, self.fh_rnxobs)

        elif blk_num == 4047:  # BDSRaw
            if uGNSS.BDS not in self.sys_t or not self.flg_rnxnav:
                return 0
            sys, prn = self.decode_head(buff, k)
            k += 7
            # src 28: B1I (2I), 29: B2I (7I), 30: B3I (6I)
            crcpass, cnt, src, _, ch = _ST_NAV_SUB.unpack_from(buff, k)
            k += 5

            if crcpass != 1:
                if self.monlevel > 2:
                    print("crc error in BDSRaw " +
                          "{:6d}\t{:2d}\t{:1d}\t{:1d}\t{:2d}".
                          format(int(self.tow), prn, crcpass, cnt, src))
                return -1

            if src == 28:  # only D1 is supported
                msg = _swap_u32(buff, k, 10)
                sat = prn2sat(sys, prn)
                if prn > 5 and prn < 59:
                    eph = self.rn.decode_bds_d1(
                        self.week, self.tow, sat, msg)
                else:
                    eph = self.rn.decode_bds_d2(
                        self.week, self.tow, sat, msg)

                if eph is not None:
                    self.re.rnx_nav_body(eph, self.fh_rnxnav)

        elif blk_num in (4069, 4270, 4271):  # QZSRawL6, QZSRawL6D, QZSRawL6E
            if not self.flg_qzsl6:
                return 0
            sys, prn = self.decode_head(buff, k)
            k += 7
            parity, rscnt, src, res, ch = _ST_NAV_SUB.unpack_from(buff, k)
            k += 5
            if parity == 0:
                if self.monlevel > 2:
                    print("crc error in QZSRawL6 " +
                          "{:6d}\t{:2d}\t{:1d}\t{:1d}\t{:2d}".
                          format(int(self.tow), prn, parity, rscnt, src))
                return -1

            msg = _swap_u32(buff, k, 63)
            self.fh_qzsl6.write(
                f"{self.week:4d}\t{self.tow:6.1f}\t{prn:3d}\t"
                f"{src:1d}\t{250:3d}\t{msg[:250].hex()}\n")

        elif blk_num == 4093:  # NAVICRaw
            if uGNSS.IRN not in self.sys_t or not self.flg_rnxnav:
                return 0
            sys, prn = self.decode_head(buff, k)
            k += 7
            crcpass, cnt, src, _, ch = _ST_NAV_SUB.unpack_from(buff, k)
            k += 5

            if crcpass != 1:
                if self.monlevel > 2:
                    print("crc error in NAVICRaw " +
                          "{:6d}\t{:2d}\t{:1d}\t{:1d}\t{:2d}".
                          format(int(self.tow), prn, crcpass, cnt, src))
                return -1

            msg = _swap_u32(buff, k, 10)
            sat = prn2sat(sys, prn)
            eph = self.rn.decode_irn_lnav(self.week, self.tow, sat, msg)
            if eph is not None:
                self.re.rnx_nav_body(eph, self.fh_rnxnav)

        elif blk_num == 4218:  # BDSRawB1C
            if uGNSS.BDS not in self.sys_t or not self.flg_rnxnav:
                return 0
            sys, prn = self.decode_head(buff, k)
            k += 7
            crcsf2, crcsf3, src, _, ch = _ST_NAV_SUB.unpack_from(buff, k)
            k += 5

            if crcsf2 != 1 or crcsf3 != 1:
                if self.monlevel > 2:
                    print("crc error in BDSRawB1C " +
                          "{:6d}\t{:2d}\t{:1d}\t{:1d}\t{:2d}".
                          format(int(self.tow), prn, (crcsf2<<1)|crcsf3,
                                 cnt, src))
                return -1

            v = _swap_u32(buff, k, 57)
            prn_ = bs.unpack_from('u6', v, 0)[0]
            if prn != prn_:
                return

            # data2: 600b, errCorr2: 8b, data3: 264b, soh: 8b
            msg = bytearray(228)
            msg[0:75] = v[9:84]
            msg[75] = crcsf2 << 1 | crcsf3
            msg[76:109] = v[159:225]
            msg[109] = bs.unpack_from('u8', v, 21)[0]
            msg = bytes(msg)

            sat = prn2sat(sys, prn)
            eph = self.rn.decode_bds_b1c(self.week, self.tow, sat, msg)
            if eph is not None:
                self.re.rnx_nav_body(eph, self.fh_rnxnav)

        elif blk_num == 4219:  # BDSRawB2a
            if uGNSS.BDS not in self.sys_t or not self.flg_rnxnav:
                return 0
            sys, prn = self.decode_head(buff, k)
            k += 7
            crcpass, cnt, src, _, ch = _ST_NAV_SUB.unpack_from(buff, k)
            k += 5

            if crcpass != 1:
                if self.monlevel > 2:
                    print("crc error in BDSRawB2a " +
                          "{:6d}\t{:2d}\t{:1d}\t{:2d}".
                          format(int(self.tow), prn, crcpass, cnt))
                return -1

            msg = _swap_u32(buff, k, 10)
            sat = prn2sat(sys, prn)
            eph = self.rn.decode_bds_b2a(self.week, self.tow, sat, msg)
            if eph is not None:
                self.re.rnx_nav_body(eph, self.fh_rnxnav)

        elif blk_num in (4221, 4227):  # GPSRawL1C, QZSRawL1C
            if (blk_num == 4221 and (uGNSS.GPS not in self.sys_t or
                (not self.flg_gpscnav2 and not self.flg_rnxnav))) or \
               (blk_num == 4227 and (uGNSS.QZS not in self.sys_t or
                (not self.flg_qzscnav2 and not self.flg_rnxnav))):
                return 0
            sys, prn = self.decode_head(buff, k)
            k += 7
            crcsf2, crcsf3, src, _, ch = _ST_NAV_SUB.unpack_from(buff, k)
            k += 5

            if crcsf2 != 1 or crcsf3 != 1:
                if self.monlevel > 2:
                    print("crc error in GPSRawL1C, QZSRawL1C " +
                          "{:6d}\t{:2d}\t{:1d}\t{:1d}\t{:2d}".
                          format(int(self.tow), prn,
                                 crcsf2, crcsf3, src))
                return -1

            blen = (1800+7)//8
            msg = _swap_u32(buff, k, 57)

            if (sys == uGNSS.GPS and self.flg_gpscnav2) or \
               (sys == uGNSS.QZS and self.flg_qzscnav2):
                self.fh_gpscnav2.write(
                    f"{self.week:4d}\t{int(self.tow):6d}\t{prn:3d}\t"
                    f"{src:1d}\t{blen:3d}\t{msg[:blen].hex()}\n")

            if self.flg_rnxnav:
                sat = prn2sat(sys, prn)
                eph = self.rn.decode_gps_cnav2(self.week, self.tow, sat, msg)
                if eph is not None:
                    self.re.rnx_nav_body(eph, self.fh_rnxnav)

        elif blk_num in (4228, 4246):  # QZSRawL1S, QZSRawL5S
            if uGNSS.QZS not in self.sys_t or \
                    (not self.flg_qzsl1s and not self.flg_qzsl5s):
                return 0

            src_t = {24: 0, 25: 1, 33: 2, 39: 3}  # L1C/A, L5, L1S, L5S
            sys, prn = self.decode_head(buff, k)
            k += 7
            crc, cnt, src, freq, ch = _ST_NAV_SUB.unpack_from(buff, k)
            k += 5

            if crc != 1:
                if self.monlevel > 2:
                    print("crc error in QZSRawL1S, QZSRawL5S " +
                          "{:6d}\t{:2d}\t{:1d}\t{:1d}\t{:2d}".
                          format(int(self.tow), prn, crc, cnt, src))
                return -1

            if src not in src_t:
                if self.monlevel > 0:
                    print("src not recognized in QZSRawL1S/QZSRawL5S " +
                          "{:2d}".format(src))
                return -1

            msg = bytearray(_swap_u32(buff, k, 8))
            itype = src_t[src]
            self.output_sbas(prn, msg, self.fh_sbas, itype)

        elif blk_num == 4242:  # BDSRawB2b
            if uGNSS.BDS not in self.sys_t or \
                    (not self.flg_bdsb2b and not self.flg_rnxnav):
                return 0

            sys, prn = self.decode_head(buff, k)
            k += 7
            crcpass, _, src, _, ch = _ST_NAV_SUB.unpack_from(buff, k)
            k += 5

            if crcpass != 1:
                if self.monlevel > 2:
                    print("crc error in BDSRawB2b " +
                          "{:6d}\t{:2d}\t{:1d}\t{:2d}".
                          format(int(self.tow), prn, crcpass, src))
                return -1

            # 984 symbols of a BeiDou B2b navigation frame
            # 8 unused bits in NAVBits[30]
            msg = _swap_u32(buff, k, 16)

            if self.flg_bdsb2b and prn >= 59:
                # skip MSB 12bit
                self.fh_bdsb2b.write(
                    f"{self.week:4d}\t{int(self.tow):6d}\t{prn:3d}\t"
                    f"{64:3d}\t{msg[1]&0xf:01x}{msg[2:].hex()}\n")

            if self.flg_rnxnav and prn < 59:
                sat = prn2sat(sys, prn)
                eph = self.rn.decode_bds_b2b(self.week, self.tow, sat, msg)
                if eph is not None:
                    self.re.rnx_nav_body(eph, self.fh_rnxnav)

        elif blk_num == 4262:  # NAVICRawL1
            if uGNSS.IRN not in self.sys_t or not self.flg_rnxnav:
                return 0
            sys, prn = self.decode_head(buff, k, sysref=uGNSS.IRN)
            k += 7
            crc_sf2, crc_sf3, src, _, ch = _ST_NAV_SUB.unpack_from(buff, k)
            k += 5

            if crc_sf2 != 1 or crc_sf3 != 1:
                if self.monlevel > 2:
                    print("crc error in NAVICRawL1 " +
                          "{:6d}\t{:2d}\t{:1d}\t{:1d}\t{:2d}".
                          format(int(self.tow), prn, crc_sf2, crc_sf3,
                                 src))
                return -1

            msg = _swap_u32(buff, k, 57)
            sat = prn2sat(sys, prn)
            eph = self.rn.decode_irn_l1nav(self.week, self.tow, sat, msg)
            if eph is not None:
                self.re.rnx_nav_body(eph, self.fh_rnxnav)

        elif blk_num in (4095, 5891):  # GPS/QZS Decoded Message
            if not self.flg_rnxnav:
                return 0
            if (blk_num == 4095 and uGNSS.GPS not in self.sys_t) or \
               (blk_num == 5891 and uGNSS.QZS not in self.sys_t):
                return 0
            eph = self.decode_gpsnav(buff, k)
            if eph is not None:
                self.re.rnx_nav_body(eph, self.fh_rnxnav)

        elif blk_num == 5894:  # GPS UTC Decoded Message
            pass

        elif blk_num == 5896:  # SBAS L1 Decoded Message
            pass

        return 0


def decode(f, opt, args):

    print("Decoding {}".format(f))

    bdir, fname = os.path.split(f)

    prefix = fname.removesuffix('.sbf')
    prefix = str(Path(bdir) / prefix) if bdir else prefix
    sbfdec = sbf(opt, prefix=prefix, gnss_t=args.gnss)
    sbfdec.monlevel = 1
    sbfdec.skip_crc = getattr(args, 'skip_crc', False)
    nep = 0
    nep_max = 0

    if fname.startswith('sept'):
        sbfdec.re.anttype = "JAVRINGANT_DM   JVDM"
        sbfdec.re.rectype = "SEPT MOSAIC-G5      "
    elif fname.startswith('sep3'):
        sbfdec.re.anttype = "JAVRINGANT_DM   JVDM"
        sbfdec.re.rectype = "SEPT POLARX5        "
    else:
        sbfdec.re.anttype = args.antenna
        sbfdec.re.rectype = args.receiver

    path = str(Path(bdir) / fname) if bdir else fname
    blen = os.path.getsize(path)
    with open(path, 'rb') as f:
        msg = f.read(blen)
        mv = memoryview(msg)
        find = msg.find
        unpack_hdr = _ST_HDR.unpack_from
        crc_hqx = binascii.crc_hqx
        skip_crc = sbfdec.skip_crc
        mon = sbfdec.monlevel
        dec = sbfdec.decode
        k = 0
        while True:
            k = find(b'$@', k)
            if k < 0 or k + 8 > blen:
                break
            crc_, id_, len_ = unpack_hdr(msg, k+2)
            if len_ < 8 or (len_ & 3) != 0 or k + len_ > blen:
                k += 2
                continue
            if not skip_crc and crc_hqx(mv[k+4:k+len_], 0) != crc_:
                if mon > 0:
                    print(f"checksum error: id={id_}.")
                k += 2
                continue

            dec(mv[k:k+len_], len_)
            k += len_

            nep += 1
            if nep_max > 0 and nep >= nep_max:
                break

    sbfdec.file_close()


def main():

    # Parse command line arguments
    #
    parser = argparse.ArgumentParser(description="Septentrio SBF converter")

    # Input file and folder
    #
    parser.add_argument(
        "inpFileName",  help="Input SBF file(s) (wildcards allowed)")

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
                        help="Skip CRC16 checksum verification for faster decoding")

    # Retrieve all command line arguments
    #
    args = parser.parse_args()

    opt = rcvOpt()

    opt.flg_rnxobs = True
    opt.flg_rnxnav = not args.no_nav

    opt.flg_gpslnav = not args.no_nav
    opt.flg_gpscnav = not args.no_nav
    opt.flg_gpscnav2 = False

    opt.flg_qzsl6 = not args.no_nav
    opt.flg_qzslnav = not args.no_nav
    opt.flg_qzscnav = not args.no_nav
    opt.flg_qzscnav2 = not args.no_nav
    opt.flg_qzsl1s = not args.no_nav
    opt.flg_qzsl5s = not args.no_nav

    opt.flg_gale6 = not args.no_nav
    opt.flg_galinav = not args.no_nav
    opt.flg_galfnav = False

    opt.flg_bdsb1c = False
    opt.flg_bdsb2a = False
    opt.flg_bdsb2b = not args.no_nav
    opt.flg_bdsd12 = False

    opt.flg_gloca = not args.no_nav

    opt.flg_irnnav = not args.no_nav
    opt.flg_sbas = not args.no_nav

    opt.useL1CB = args.useL1CB

    # Start processing pool
    #
    with mp.Pool(processes=args.jobs) as pool:
        pool.starmap(decode, [(f, opt, args) for f in glob(args.inpFileName)])


# Call main function
#
if __name__ == "__main__":
    main()
