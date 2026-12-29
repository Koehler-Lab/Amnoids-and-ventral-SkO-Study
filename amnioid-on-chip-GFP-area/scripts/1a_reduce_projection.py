#!/usr/bin/env python3
"""Reduce a multi-position Nikon .nd2 z-stack to one small file per chip (maximum projection).

Usage
-----
    python 1a_reduce_projection.py <file.nd2> <output_folder> <bin>

    <bin>  in-plane binning factor applied after the projection (2 was used for the paper:
           10x objective, 1.7 um pixels -> 3.4 um pixels)

Assumptions about the acquisition (true for the chips in the paper)
-------------------------------------------------------------------
* one stage position per chip, named in the .nd2 file (for example "A3-d19CHIR");
* channel 0 = GFP reporter, channel 1 = RFP, channel 2 = transmitted light;
* frames are stored position by position, plane by plane (frame = position * Z + z).

Output: <output_folder>/P<position>_<name>.npz with
    gfp_max, rfp_max   maximum projections along z (uint16, binned)
    gfp_arg, rfp_arg   z index of the maximum
    gfp_xz, gfp_yz ... side projections
    td_focus           sharpest transmitted-light plane (used to find the two rows of posts)
    px_um, z_um, name  pixel size after binning, z step, position name

Only gfp_max, td_focus, px_um and name are used for Extended Data Fig. 8j.
The file is read one frame at a time, so memory use stays small even for files of 10-30 GB.
Positions already written are skipped, so an interrupted run can be restarted.
"""
import nd2, sys, os, numpy as np, time

src, outdir, binf = sys.argv[1], sys.argv[2], int(sys.argv[3])
os.makedirs(outdir, exist_ok=True)


def binimg(a, b):
    """Mean-bin a 2D image by an integer factor."""
    if b == 1:
        return a
    Y, X = (a.shape[0] // b) * b, (a.shape[1] // b) * b
    return a[:Y, :X].reshape(Y // b, b, X // b, b).mean(axis=(1, 3))


with nd2.ND2File(src) as f:
    sz = dict(f.sizes); P = sz.get('P', 1); Z = sz['Z']; C = sz['C']
    names = [None] * P
    for loop in f.experiment:
        if loop.type == "XYPosLoop":
            names = [pt.name for pt in loop.parameters.points]
    vox = f.voxel_size()
    for p in range(P):
        nm = (names[p] or f"unnamed{p}").replace(' ', '').replace('/', '_')
        out = os.path.join(outdir, f"P{p:02d}_{nm}.npz")
        if os.path.exists(out):
            continue
        t0 = time.time()
        mx = None
        for z in range(Z):
            fr = f.read_frame(p * Z + z)  # C, Y, X
            fl = fr[:2]                   # the two fluorescence channels
            if mx is None:
                mx = fl.copy(); arg = np.zeros(fl.shape, np.uint8)
                xz = np.zeros((2, Z, fl.shape[2]), np.uint16); yz = np.zeros((2, Z, fl.shape[1]), np.uint16)
                zprof = np.zeros((2, Z)); tdfoc = np.zeros(Z); tds = []
            else:
                m = fl > mx; mx[m] = fl[m]; arg[m] = z
            xz[:, z] = fl.max(axis=1); yz[:, z] = fl.max(axis=2)
            zprof[:, z] = fl.reshape(2, -1).mean(axis=1)
            # transmitted light: keep every plane, score its sharpness by gradient energy
            td = binimg(fr[2].astype(np.float32), binf)
            gy, gx = np.gradient(td[::2, ::2]); tdfoc[z] = (gx**2 + gy**2).mean()
            tds.append(td.astype(np.uint16))
        zb = int(np.argmax(tdfoc))
        np.savez_compressed(out,
            gfp_max=binimg(mx[0].astype(np.float32), binf).astype(np.uint16),
            rfp_max=binimg(mx[1].astype(np.float32), binf).astype(np.uint16),
            gfp_arg=arg[0][::binf, ::binf], rfp_arg=arg[1][::binf, ::binf],
            gfp_xz=xz[0][:, ::binf], rfp_xz=xz[1][:, ::binf], gfp_yz=yz[0][:, ::binf], rfp_yz=yz[1][:, ::binf],
            zprof=zprof, td_focus=tds[zb], td_mid=tds[Z // 2], td_zbest=zb, tdfoc=tdfoc,
            px_um=vox.x * binf, z_um=vox.z, name=str(names[p]), src=os.path.basename(src))
        print(p, nm, round(time.time() - t0, 1), 's', flush=True)
print("DONE", flush=True)
