"""
RTCM 3 messages decoder

[1] RTCM Standard 10403.4 Differential GNSS Services -
    Version 3 with Amendment 1, November, 2024

@author: Rui Hirokawa
"""

import argparse
from glob import glob
import math
import multiprocessing as mp
import numpy as np
import os
from pathlib import Path

from cssrlib.gnss import uGNSS, uTYP, uSIG, rSigRnx, Obs, gtime_t, timediff, \
    sat2prn
from cssrlib.rawnav import rcvDec, rcvOpt

from cssrlib.rtcm import rtcm, _crc24q

_NAV_MTS = frozenset((1019, 1020, 1041, 1042, 1043, 1044, 1045, 1046))
_SCAN_MTS = frozenset((1005, 1006, 1007, 1008, 1013, 1032, 1033, 1230))


class rtcmDec(rcvDec):
    tow = -1
    week = -1
    sat = []
    sys = []
    prn = []
    nsat = 0
    nmax = 96
    nsigmax = 7

    pr = []
    cp = []
    dp = []

    def __init__(self, opt=None, prefix='', gnss_t='GECJ'):
        super().__init__(opt, prefix, gnss_t)

        self.sig_tab = {}

        if 'G' in gnss_t:
            self.sig_tab[uGNSS.GPS] = {
                uTYP.C: [rSigRnx('GC1C'), rSigRnx('GC1W'), rSigRnx('GC2W'),
                         rSigRnx('GC2L'), rSigRnx('GC5Q'), rSigRnx('GC1L')],
                uTYP.L: [rSigRnx('GL1C'), rSigRnx('GL1W'), rSigRnx('GL2W'),
                         rSigRnx('GL2L'), rSigRnx('GL5Q'), rSigRnx('GL1L')],
                uTYP.S: [rSigRnx('GS1C'), rSigRnx('GS1W'), rSigRnx('GS2W'),
                         rSigRnx('GS2L'), rSigRnx('GS5Q'), rSigRnx('GS1L')],
            }

        if 'R' in gnss_t:
            self.sig_tab[uGNSS.GLO] = {
                uTYP.C: [rSigRnx('RC1C'), rSigRnx('RC1P'), rSigRnx('RC2C'),
                         rSigRnx('RC2P'), rSigRnx('RC3X')],
                uTYP.L: [rSigRnx('RL1C'), rSigRnx('RL1P'), rSigRnx('RL2C'),
                         rSigRnx('RL2P'), rSigRnx('RL3X')],
                uTYP.S: [rSigRnx('RS1C'), rSigRnx('RS1P'), rSigRnx('RS2C'),
                         rSigRnx('RS2P'), rSigRnx('RS3X')],
            }

        if 'E' in gnss_t:
            self.sig_tab[uGNSS.GAL] = {
                uTYP.C: [rSigRnx('EC1C'), rSigRnx('EC5Q'), rSigRnx('EC7Q'),
                         rSigRnx('EC8Q'), rSigRnx('EC6C')],
                uTYP.L: [rSigRnx('EL1C'), rSigRnx('EL5Q'), rSigRnx('EL7Q'),
                         rSigRnx('EL8Q'), rSigRnx('EL6C')],
                uTYP.S: [rSigRnx('ES1C'), rSigRnx('ES5Q'), rSigRnx('ES7Q'),
                         rSigRnx('ES8Q'), rSigRnx('ES6C')],
            }

        if 'C' in gnss_t:
            self.sig_tab[uGNSS.BDS] = {
                uTYP.C: [rSigRnx('CC1P'), rSigRnx('CC2I'), rSigRnx('CC5P'),
                         rSigRnx('CC6I'), rSigRnx('CC7D'), rSigRnx('CC7I')],
                uTYP.L: [rSigRnx('CL1P'), rSigRnx('CL2I'), rSigRnx('CL5P'),
                         rSigRnx('CL6I'), rSigRnx('CL7D'), rSigRnx('CL7I')],
                uTYP.S: [rSigRnx('CS1P'), rSigRnx('CS2I'), rSigRnx('CS5P'),
                         rSigRnx('CS6I'), rSigRnx('CS7D'), rSigRnx('CS7I')],
            }

        if 'J' in gnss_t:
            self.sig_tab[uGNSS.QZS] = {
                uTYP.C: [rSigRnx('JC1C'), rSigRnx('JC1E'), rSigRnx('JC1L'),
                         rSigRnx('JC2L'), rSigRnx('JC5Q'), rSigRnx('JC6X')],
                uTYP.L: [rSigRnx('JL1C'), rSigRnx('JL1E'), rSigRnx('JL1L'),
                         rSigRnx('JL2L'), rSigRnx('JL5Q'), rSigRnx('JL6X')],
                uTYP.S: [rSigRnx('JS1C'), rSigRnx('JS1E'), rSigRnx('JS1L'),
                         rSigRnx('JS2L'), rSigRnx('JS5Q'), rSigRnx('JS6X')],
            }

        if 'S' in gnss_t:
            self.sig_tab[uGNSS.SBS] = {
                uTYP.C: [rSigRnx('SC1C'), rSigRnx('SC5X')],
                uTYP.L: [rSigRnx('SL1C'), rSigRnx('SL5X')],
                uTYP.S: [rSigRnx('SS1C'), rSigRnx('SS5X')],
            }

        if 'I' in gnss_t:
            self.sig_tab[uGNSS.IRN] = {
                uTYP.C: [rSigRnx('IC5A'), rSigRnx('IC9A')],
                uTYP.L: [rSigRnx('IL5A'), rSigRnx('IL9A')],
                uTYP.S: [rSigRnx('IS5A'), rSigRnx('IS9A')],
            }

        foutname = getattr(opt, 'foutname', None) if opt is not None else None
        self.rtcm = rtcm(foutname=foutname)
        self.time_p = gtime_t()

        self.epoch_sats = {}
        self.epoch_P = []
        self.epoch_L = []
        self.epoch_S = []
        self.epoch_lli = []
        self.nsig_max = 0
        self.sig_col = {}
        self._obs_sig_map_cache = {}
        self.obs = None

        self.finalize_scan()

    def finalize_scan(self):
        """Apply metadata and filter signal table from pre-scan results."""
        use_l1cb = getattr(self, 'useL1CB', False)
        if hasattr(self, 're'):
            self.re.anttype = self.rtcm.ant_desc
            if self.rtcm.ant_serial:
                self.re.ant = self.rtcm.ant_serial
            if self.rtcm.rcv_type:
                self.re.rectype = self.rtcm.rcv_type
            if self.rtcm.rcv_serial:
                self.re.rec = self.rtcm.rcv_serial
            self.re.recver = self.rtcm.firm_ver
            if self.rtcm.pos_arp is not None:
                self.re.pos = self.rtcm.pos_arp
            if self.rtcm.ant_height:
                self.re.dant[0] = self.rtcm.ant_height
            self.re.glo_bias = self.rtcm.glo_bias

        msm_sigs = self.rtcm.msm_sigs
        if msm_sigs:
            for sys in list(self.sig_tab.keys()):
                seen = msm_sigs.get(sys)
                if not seen:
                    self.sig_tab[sys][uTYP.C] = []
                    self.sig_tab[sys][uTYP.L] = []
                    self.sig_tab[sys][uTYP.S] = []
                    continue

                seen_eff = set(seen)
                if use_l1cb and sys == uGNSS.QZS and uSIG.L1E in seen_eff:
                    seen_eff.discard(uSIG.L1E)
                    seen_eff.add(uSIG.L1C)

                cur_l = self.sig_tab[sys][uTYP.L]
                keep_sigs = [s.sig for s in cur_l if s.sig in seen_eff]
                kept_set = set(keep_sigs)
                for usig in sorted(seen_eff, key=int):
                    if usig not in kept_set:
                        keep_sigs.append(usig)
                        kept_set.add(usig)

                self.sig_tab[sys][uTYP.C] = [
                    rSigRnx(sys, uTYP.C, us) for us in keep_sigs]
                self.sig_tab[sys][uTYP.L] = [
                    rSigRnx(sys, uTYP.L, us) for us in keep_sigs]
                self.sig_tab[sys][uTYP.S] = [
                    rSigRnx(sys, uTYP.S, us) for us in keep_sigs]

        if hasattr(self, 're'):
            self.re.sig_tab = self.sig_tab

        self.nsig_max = max(
            (len(self.sig_tab[s][uTYP.L]) for s in self.sig_tab), default=0)
        self.nsig[uTYP.C] = self.nsig_max
        self.nsig[uTYP.L] = self.nsig_max
        self.nsig[uTYP.D] = 0
        self.nsig[uTYP.S] = self.nsig_max

        self.sig_col = {}
        for sys, d_sys in self.sig_tab.items():
            for idx, rsig in enumerate(d_sys[uTYP.L]):
                self.sig_col[(sys, rsig.sig)] = idx
        if use_l1cb and uGNSS.QZS in self.sig_tab:
            c_idx = self.sig_col.get((uGNSS.QZS, uSIG.L1C), 0)
            self.sig_col[(uGNSS.QZS, uSIG.L1E)] = c_idx
        self._obs_sig_map_cache.clear()

    def init_obs(self, time):
        self.obs = Obs()
        self.obs.time = time
        self.obs.sig = self.sig_tab
        self.epoch_sats = {}
        self.epoch_P = []
        self.epoch_L = []
        self.epoch_S = []
        self.epoch_lli = []

    def add_obs(self, obs):
        sys = next(iter(obs.sig))
        if sys not in self.sig_tab:
            return

        l_sigs = obs.sig[sys][uTYP.L]
        sig_key = (sys, tuple(rs.sig for rs in l_sigs))
        col_pairs = self._obs_sig_map_cache.get(sig_key)
        if col_pairs is None:
            sig_col = self.sig_col
            pairs = []
            for k, rs in enumerate(l_sigs):
                dst = sig_col.get((sys, rs.sig))
                if dst is not None:
                    pairs.append((k, dst, rs.sig == uSIG.L1E))
            col_pairs = tuple(pairs)
            self._obs_sig_map_cache[sig_key] = col_pairs

        if not col_pairs:
            return

        use_l1cb_qzs = getattr(self, 'useL1CB', False) and sys == uGNSS.QZS
        nsig_max = self.nsig_max
        epoch_sats = self.epoch_sats
        epoch_P = self.epoch_P
        epoch_L = self.epoch_L
        epoch_S = self.epoch_S
        epoch_lli = self.epoch_lli

        sats = obs.sat.tolist()
        P_rows = obs.P.tolist()
        L_rows = obs.L.tolist()
        S_rows = obs.S.tolist()
        lli_rows = obs.lli.tolist()
        isnan = math.isnan

        for r_idx, sat in enumerate(sats):
            erow = epoch_sats.get(sat)
            if erow is None:
                erow = len(epoch_P)
                epoch_sats[sat] = erow
                row_P = [0.0] * nsig_max
                row_L = [0.0] * nsig_max
                row_S = [0.0] * nsig_max
                row_lli = [0] * nsig_max
                epoch_P.append(row_P)
                epoch_L.append(row_L)
                epoch_S.append(row_S)
                epoch_lli.append(row_lli)
            else:
                row_P = epoch_P[erow]
                row_L = epoch_L[erow]
                row_S = epoch_S[erow]
                row_lli = epoch_lli[erow]

            src_P = P_rows[r_idx]
            src_L = L_rows[r_idx]
            src_S = S_rows[r_idx]
            src_lli = lli_rows[r_idx]

            for k, dst, is_l1e in col_pairs:
                pv = src_P[k]
                lv = src_L[k]
                sv = src_S[k]
                if isnan(pv):
                    pv = 0.0
                if isnan(lv):
                    lv = 0.0
                if isnan(sv):
                    sv = 0.0
                if use_l1cb_qzs and is_l1e and row_P[dst] != 0.0:
                    continue
                if pv != 0.0:
                    row_P[dst] = pv
                if lv != 0.0:
                    row_L[dst] = lv
                if sv != 0.0:
                    row_S[dst] = sv
                row_lli[dst] |= src_lli[k]

    def flush_obs(self):
        if not self.epoch_sats or not self.flg_rnxobs:
            return
        sats = list(self.epoch_sats.keys())
        order = sorted(range(len(sats)), key=sats.__getitem__)
        obs = self.obs
        obs.sat = np.array([sats[i] for i in order], dtype=np.int32)
        obs.P = np.array([self.epoch_P[i] for i in order], dtype=np.float64)
        obs.L = np.array([self.epoch_L[i] for i in order], dtype=np.float64)
        obs.D = None
        obs.S = np.array([self.epoch_S[i] for i in order], dtype=np.float64)
        obs.lli = np.array([self.epoch_lli[i] for i in order], dtype=np.int32)

        self.re.rnx_obs_header(obs.time, self.fh_rnxobs)
        self.re.rnx_obs_body(obs, self.fh_rnxobs)

        self.epoch_sats = {}
        self.epoch_P = []
        self.epoch_L = []
        self.epoch_S = []
        self.epoch_lli = []

    def decode(self, buff, len_, sys=[], prn=[], scanmode=False):
        """ decode RTCM binary messages """

        _, obs, eph, geph, seph = self.rtcm.decode(buff, scanmode=scanmode)

        if scanmode:
            return

        if self.flg_rnxobs and obs is not None:
            self.time = obs.time

            if timediff(self.time, self.time_p) != 0.0:
                if self.epoch_sats:
                    self.flush_obs()
                self.init_obs(obs.time)

            self.add_obs(obs)
            self.time_p = self.time

        if self.flg_rnxnav:
            if eph is not None:
                sys, _ = sat2prn(eph.sat)
                if sys in self.sig_tab:
                    self.re.rnx_nav_body(eph, self.fh_rnxnav)

            if geph is not None:
                sys, _ = sat2prn(geph.sat)
                if sys in self.sig_tab:
                    self.re.rnx_gnav_body(geph, self.fh_rnxnav)

            if seph is not None:
                sys, _ = sat2prn(seph.sat)
                if sys in self.sig_tab:
                    self.re.rnx_snav_body(seph, self.fh_rnxnav)


def scan_frames(msg, skip_crc=False, monlevel=1):
    """Find valid RTCM3 frame byte ranges (offset, payload_len)."""
    blen = len(msg)
    find = msg.find
    crc24q = _crc24q
    frames = []
    k = 0
    while True:
        k = find(b'\xd3', k)
        if k < 0 or k + 6 > blen:
            break
        if (msg[k+1] & 0xFC) != 0:
            k += 1
            continue
        mlen = ((msg[k+1] & 0x03) << 8) | msg[k+2]
        total = 3 + mlen + 3
        if mlen < 2 or k + total > blen:
            k += 1
            continue
        if not skip_crc and crc24q(msg, k, total) != 0:
            if monlevel > 0:
                msgtype = (msg[k+3] << 4) | (msg[k+4] >> 4)
                print(f"checksum error: len={mlen} msgtype={msgtype}")
            k += 1
            continue
        frames.append((k, mlen))
        k += total
    return frames


def decode(f, opt, args):

    bdir, fname = os.path.split(f)

    prefix = Path(fname).stem
    prefix = str(Path(bdir) / prefix) if bdir else prefix

    opt_local = rcvOpt()
    for attr, val in vars(opt).items():
        setattr(opt_local, attr, val)
    for attr in dir(opt):
        if attr.startswith('flg_') or attr == 'useL1CB':
            setattr(opt_local, attr, getattr(opt, attr))
    opt_local.foutname = (prefix + '.log') if getattr(args, 'log', False) else None

    rtcmdec = rtcmDec(opt=opt_local, prefix=prefix, gnss_t=args.gnss)
    rtcmdec.monlevel = 2 if getattr(args, 'log', False) else 1
    rtcmdec.rtcm.monlevel = rtcmdec.monlevel
    if args.weekref > 0:
        rtcmdec.rtcm.week = args.weekref

    path = str(Path(bdir) / fname) if bdir else fname
    with open(path, 'rb') as fh:
        msg = fh.read()
    mv = memoryview(msg)
    skip_crc = getattr(args, 'skip_crc', False)
    no_nav = not rtcmdec.flg_rnxnav

    print(f"Pre-scanning {f}")
    frames = scan_frames(msg, skip_crc=skip_crc, monlevel=rtcmdec.monlevel)
    rtcm_obj = rtcmdec.rtcm
    is_msm = rtcm_obj.is_msmtype
    for k, mlen in frames:
        mt = (msg[k+3] << 4) | (msg[k+4] >> 4)
        if mt in _SCAN_MTS or is_msm(mt):
            rtcm_obj.dlen = mlen + 6
            rtcmdec.decode(mv[k:k+mlen+3], mlen + 3, scanmode=True)

    if rtcm_obj.week <= 0:
        raise ValueError(
            f"Could not determine GPS reference week from {f}; "
            "please pass --weekref <week>.")

    rtcmdec.finalize_scan()
    if rtcm_obj.leaps > 0 and rtcmdec.flg_rnxnav:
        pass

    print(f"Decoding     {f}")
    dec = rtcmdec.decode
    for k, mlen in frames:
        if no_nav:
            mt = (msg[k+3] << 4) | (msg[k+4] >> 4)
            if mt in _NAV_MTS:
                continue
        rtcm_obj.dlen = mlen + 6
        dec(mv[k:k+mlen+3], mlen + 3, scanmode=False)

    rtcmdec.flush_obs()
    rtcmdec.file_close()


def main():

    # Parse command line arguments
    #
    parser = argparse.ArgumentParser(description="RTCM3 converter")

    # Input file and folder
    #
    parser.add_argument("inpFileName",
                        help="Input RTCM3 file(s) (wildcards allowed)")

    parser.add_argument("--receiver", default='unknown',
                        help="Receiver type [unknown]")
    parser.add_argument("--antenna", default='unknown',
                        help="Antenna type [unknown]")

    parser.add_argument("-g", "--gnss", default='GRECIJ',
                        help="GNSS [GRECIJ]")

    parser.add_argument("--weekref", type=int, default=0,
                        help="GPS week number reference [auto from MT1013]")

    parser.add_argument("-j", "--jobs", default=int(mp.cpu_count() / 2),
                        type=int, help='Max. number of parallel processes')

    parser.add_argument("--useL1CB", action='store_true',
                        help="use L1C/B as like L1C/A for QZS")

    parser.add_argument("--no-nav", action='store_true',
                        help="Skip navigation message decoding (RINEX obs only)")

    parser.add_argument("--skip-crc", action='store_true',
                        help="Skip CRC-24Q checksum verification for faster decoding")

    parser.add_argument("--log", action='store_true',
                        help="Write verbose RTCM decode log (<prefix>.log)")

    # Retrieve all command line arguments
    #
    args = parser.parse_args()

    opt = rcvOpt()

    opt.flg_rnxobs = True
    opt.flg_rnxnav = not args.no_nav
    opt.useL1CB = args.useL1CB
    opt.foutname = None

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
