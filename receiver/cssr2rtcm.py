"""
Compact SSR messages to RTCM 3 messages converter

[1] RTCM SSR Standard Draft Version 0.9.x
[2] RTCM Standard 10403.4 Differential GNSS Services -
    Version 3 with Amendment 1, November, 2024

@author: Rui Hirokawa
"""

import argparse
from binascii import unhexlify
from glob import glob
import multiprocessing as mp
import os
import numpy as np

from cssrlib.rtcm import rtcme
from cssrlib.cssrlib import cssr, sCType
from cssrlib.gnss import char2sys, load_config, sat2prn


def decode_msg(v, tow, prn_ref, l6_ch=0, prn_ref_ext=0, l6_ch_ext=0):
    """Find valid correction message."""
    msg, msg_e = None, None

    vi_ = v[v['tow'] == tow]
    vi = vi_[(vi_['type'] == l6_ch) & (vi_['prn'] == prn_ref)]
    if len(vi) > 0:
        msg = unhexlify(vi['nav'][0])

    if prn_ref_ext > 0:
        vi = vi_[(vi_['type'] == l6_ch_ext) &
                 (vi_['prn'] == prn_ref_ext)]
        if len(vi) > 0:
            msg_e = unhexlify(vi['nav'][0])

    return msg, msg_e


def encode_msg(cs, re, msgtype, maxlen=4096):
    """Encode RTCM SSR message into a complete RTCM 3 frame."""
    re.iodssr = cs.iodssr
    re.udi = cs.udi
    re.datum = cs.datum
    re.nsat_n = cs.nsat_n
    re.sat_n = cs.sat_n
    re.lc = cs.lc
    re.grid = cs.grid
    return re.encode_frame(msgtype=msgtype, max_len=maxlen)


def out_ssr(cs, re, fc, sct, sys_t=None, inet=0):
    """Output RTCM SSR messages."""
    if cs.lc[inet].cstat & (1 << sct) == 0:
        if sct not in (sCType.META, sCType.GRID):
            return

    if sys_t is None:
        mt = re.sct2mt(sct)
        if mt > 0:
            msg = encode_msg(cs, re, mt)
            if msg:
                fc.write(msg)
    else:
        for sys in sys_t:
            mt = re.sct2mt(sct, sys)
            if mt < 0:
                continue

            if sct == sCType.PBIAS:
                has_wl = any(
                    sat2prn(s)[0] == sys and bool(cs.lc[inet].wl.get(s))
                    for s in cs.lc[inet].pbias
                ) if hasattr(cs.lc[inet], 'wl') and cs.lc[inet].wl else False
                if has_wl:
                    re.iexpb = 1
                    msg_ex = encode_msg(cs, re, mt + 5)  # E90-E94 before E85-E89
                    if msg_ex:
                        fc.write(msg_ex)
                else:
                    re.iexpb = 0

            msg = encode_msg(cs, re, mt)
            if msg:
                fc.write(msg)

    cs.lc[inet].cstat &= ~(1 << sct)


def process(infile, outfile, args):
    """Convert a QZS L6 hex text file into RTCM 3 SSR messages."""
    dtype = [('wn', 'int'), ('tow', 'int'), ('prn', 'int'),
             ('type', 'int'), ('len', 'int'), ('nav', 'S500')]
    v = np.genfromtxt(infile, dtype=dtype)
    if len(v) == 0:
        return

    cs = cssr()
    cs.monlevel = args.monlevel
    cs.read_griddef(args.griddef)

    re = rtcme()
    re.gtype = 1
    re.gid = args.gid
    re.inet = re.gid
    re.mmsn = 0
    re.mmi = True
    re.rlen = 15
    re.scl_iono = 2e-3
    re.ssr_meta = []

    prn_ref = args.prnref
    l6_ch = args.l6ch
    tow0 = int(v[0]['tow'])
    tow1 = int(v[-1]['tow'])
    sys_t = char2sys(args.gnss)
    meta_sent = False

    with open(outfile, 'wb') as fc:
        for ne, tow in enumerate(range(tow0, tow1 + 1)):
            msg_, _ = decode_msg(v, tow, prn_ref, l6_ch)
            re.tow = tow
            if msg_ is not None:
                cs.decode_l6msg(msg_, 0)
                if cs.fcnt == 5:  # end of sub-frame
                    cs.decode_cssr(bytes(cs.buff), 0)

            if cs.lc[0].cstat & (1 << sCType.MASK) == 0:
                continue

            if not meta_sent or ne % 60 == 0:
                out_ssr(cs, re, fc, sCType.META)
                out_ssr(cs, re, fc, sCType.GRID)
                meta_sent = True

            out_ssr(cs, re, fc, sCType.CLOCK, sys_t)
            out_ssr(cs, re, fc, sCType.ORBIT, sys_t)
            out_ssr(cs, re, fc, sCType.URA, sys_t)
            out_ssr(cs, re, fc, sCType.CBIAS, sys_t)
            out_ssr(cs, re, fc, sCType.PBIAS, sys_t, inet=re.inet)
            out_ssr(cs, re, fc, sCType.TROP, inet=re.inet)
            out_ssr(cs, re, fc, sCType.STEC, sys_t, inet=re.inet)


def main():
    base_dir = os.path.dirname(os.path.abspath(__file__))
    default_grid = os.path.normpath(os.path.join(base_dir, '..', 'data', 'clas_grid.def'))
    default_cfg = os.path.normpath(os.path.join(base_dir, '..', 'samples', 'config_ppprtk.yml'))

    parser = argparse.ArgumentParser(
        description="QZS L6 (CSSR) to RTCM SSR converter")

    parser.add_argument("inpFileName",
                        help="Input QZS L6 file(s) (wildcards allowed)")
    parser.add_argument("-g", "--gnss", default='GEJ',
                        help="GNSS [GEJ]")
    parser.add_argument("--prnref", type=int, default=199,
                        help="QZS satellite PRN [193-210] (default:199)")
    parser.add_argument("--l6ch", type=int, default=0,
                        help="QZS satellite L6 channel [0|1] (default:0)")
    parser.add_argument("--gid", type=int, default=7,
                        help="Network ID [1-12] (default:7)")
    parser.add_argument("--griddef", default=default_grid,
                        help="Grid definition file")
    parser.add_argument("--config", default=None,
                        help="Optional YAML config file")
    parser.add_argument("--monlevel", type=int, default=0,
                        help="Monitor level [0]")
    parser.add_argument("-j", "--jobs", default=int(mp.cpu_count() / 2),
                        type=int, help='Max. number of parallel processes')

    args = parser.parse_args()

    if args.config is not None or os.path.exists(default_cfg):
        cfg_path = args.config if args.config is not None else default_cfg
        cfg = load_config(cfg_path)
        if args.griddef == default_grid and 'griddef' in cfg:
            cfg_grid = cfg['griddef']
            if not os.path.isabs(cfg_grid):
                cfg_grid = os.path.normpath(os.path.join(os.path.dirname(cfg_path), cfg_grid))
            if os.path.exists(cfg_grid):
                args.griddef = cfg_grid

    files = glob(args.inpFileName)
    tasks = [(f, os.path.splitext(f)[0] + '.rtcm3', args) for f in files]
    if len(tasks) == 1:
        process(*tasks[0])
    elif tasks:
        with mp.Pool(processes=args.jobs) as pool:
            pool.starmap(process, tasks)


if __name__ == "__main__":
    main()
