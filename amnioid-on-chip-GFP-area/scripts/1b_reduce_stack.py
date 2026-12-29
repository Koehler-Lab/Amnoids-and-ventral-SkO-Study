#!/usr/bin/env python3
"""Reduce the GFP channel of a multi-position Nikon .nd2 z-stack to one small 3D file per chip.

Usage
-----
    python 1b_reduce_stack.py <file.nd2> <output_folder> <bin>

    <bin>  in-plane binning factor (4 was used for the paper: 1.7 um pixels -> 6.8 um pixels)

Each plane of channel 0 (GFP) is mean-binned and stored as the square root of the intensity
in 8 bits, which keeps the file small (about 3 MB per chip). The measurement script squares
the values again before use.

Assumptions: channel 0 = GFP reporter; frames are stored position by position, plane by
plane (frame = position * Z + z); one named stage position per chip.

Output: <output_folder>/P<position>_<name>.npz with
    g              z-stack, uint8, sqrt-encoded, shape (Z, Y/bin, X/bin)
    px_um, z_um    pixel size after binning, z step

Used for the TJP1-GFP chips (batches #1 and #2) of Extended Data Fig. 8j.
Each file is written under a temporary name first, so an interrupted run never leaves a
truncated file behind; positions already written are skipped.
"""
import nd2, sys, os, numpy as np, time

src, outdir, b = sys.argv[1], sys.argv[2], int(sys.argv[3])
os.makedirs(outdir, exist_ok=True)

with nd2.ND2File(src) as f:
    sz = dict(f.sizes); P = sz.get('P', 1); Z = sz['Z']; names = [None] * P
    for loop in f.experiment:
        if loop.type == "XYPosLoop":
            names = [pt.name for pt in loop.parameters.points]
    vox = f.voxel_size()
    for p in range(P):
        nm = (names[p] or f"unnamed{p}").replace(' ', '')
        out = os.path.join(outdir, f"P{p:02d}_{nm}.npz"); tmp = out + ".part.npz"
        if os.path.exists(out):
            continue
        g = []
        for z in range(Z):
            fr = f.read_frame(p * Z + z)[0].astype(np.float32)
            Y, X = (fr.shape[0] // b) * b, (fr.shape[1] // b) * b
            g.append(np.clip(np.sqrt(fr[:Y, :X].reshape(Y // b, b, X // b, b).mean(axis=(1, 3))), 0, 255).astype(np.uint8))
        np.savez_compressed(tmp, g=np.stack(g), px_um=vox.x * b, z_um=vox.z); os.replace(tmp, out); print(p, nm, flush=True)
print("DONE")
