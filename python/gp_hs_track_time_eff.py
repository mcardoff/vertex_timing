#!/usr/bin/env python3
"""Hard-scatter track time efficiency against two truth references (2026-11-17, the user's question): is a track's HGTD
time right when compared with the hard-scatter VERTEX time t_HS (TruthVtx_time[0]; Fix::MISTIMED, misassignedHs and
failure_decomposition use it), or with its own truth PARTICLE's production time (TruthPart_prodVtx_time via
Track_truthPart_idx, the vertex time when the track has no particle; calcHSTimingPurity, the gated oracle rows)?

For prompt particles the two are the same; they differ for secondaries (decays, conversions, interactions), produced
after t_HS. Tracks: truth vertex 0, a valid HGTD time, 2.4 < |eta| < 4.0, pT > 1 GeV, the track quality flag, and the
TDR time cleaning (hit in the last layer; not 3.5 < |eta| < 3.9 with < 2 hits), as the talk's processing. Drawn: the
fraction with |t_trk - t_ref| < 60 ps per |eta| and per pT bin, for both references. Printed: the same overall, raw and
cleaned, and how the >= 3 sigma "misassigned" classification changes between the references.

  cd python && PYTHONNOUSERSITE=1 ~/.venv-hgtd/bin/python gp_hs_track_time_eff.py "/Users/worker/project/ntuple-hgtd/*.root" \\
      --out ../figs/tdr/gp/gp_hs_track_time_eff
"""
import argparse
import glob

import awkward as ak
import numpy as np
import uproot

import tdr_root_style as S

ap = argparse.ArgumentParser()
ap.add_argument("files")
ap.add_argument("--out", required=True)
ap.add_argument("--label", default="VBF H#rightarrowinv. (local)")
ap.add_argument("--window", type=float, default=60.0, help="ps")
ap.add_argument("--pull", type=float, default=3.0, help="the misassigned cut, in sigma (TRUTH_PULL_CUT)")
args = ap.parse_args()

BR = ["Track_truthVtx_idx", "Track_hasValidTime", "Track_time", "Track_timeRes", "Track_pt", "Track_eta", "Track_quality",
      "Track_nHGTDHits", "Track_hitInLastLayer", "Track_truthPart_idx", "TruthPart_prodVtx_time", "TruthVtx_time"]
ETA = np.round(np.arange(2.4, 4.0001, 0.2), 2)
PT = np.array([1, 1.5, 2, 3, 5, 8, 12, 20, 30])
acc = {k: [] for k in ("aeta", "pt", "dv", "dp", "sig", "clean", "haspart")}
for f in sorted(glob.glob(args.files)):
    for A in uproot.iterate(f"{f}:ntuple", BR, step_size=4000):
        m = ((A["Track_truthVtx_idx"] == 0) & (A["Track_hasValidTime"] == 1) & (A["Track_pt"] > 1.0) & (A["Track_quality"] == 1)
             & (abs(A["Track_eta"]) > 2.4) & (abs(A["Track_eta"]) < 4.0))
        T = {k: A[k][m] for k in ("Track_time", "Track_timeRes", "Track_pt", "Track_eta", "Track_nHGTDHits",
                                  "Track_hitInLastLayer", "Track_truthPart_idx")}
        tHS = A["TruthVtx_time"][:, 0]
        pidx = T["Track_truthPart_idx"]
        has = pidx >= 0
        safe = ak.where(has, pidx, 0)                                   # same jagged shape as pidx
        tpart = ak.where(has, A["TruthPart_prodVtx_time"][safe], tHS)   # no particle: its vertex's time (calcHSTimingPurity)
        ae = abs(T["Track_eta"])
        clean = T["Track_hitInLastLayer"] & ~((ae > 3.5) & (ae < 3.9) & (T["Track_nHGTDHits"] < 2))
        acc["aeta"].append(ak.to_numpy(ak.flatten(ae)))
        acc["pt"].append(ak.to_numpy(ak.flatten(T["Track_pt"])))
        acc["dv"].append(ak.to_numpy(ak.flatten(T["Track_time"] - tHS)))
        acc["dp"].append(ak.to_numpy(ak.flatten(T["Track_time"] - tpart)))
        acc["sig"].append(ak.to_numpy(ak.flatten(T["Track_timeRes"])))
        acc["clean"].append(ak.to_numpy(ak.flatten(clean)))
        acc["haspart"].append(ak.to_numpy(ak.flatten(has)))
X = {k: np.concatenate(v) for k, v in acc.items()}
X["clean"] = X["clean"].astype(bool); X["haspart"] = X["haspart"].astype(bool)
W = args.window
inV, inP = np.abs(X["dv"]) < W, np.abs(X["dp"]) < W
misV, misP = np.abs(X["dv"]) / X["sig"] >= args.pull, np.abs(X["dp"]) / X["sig"] >= args.pull
for lab, sel in (("raw times", np.ones(len(inV), bool)), ("cleaned times", X["clean"])):
    n = sel.sum()
    print(f"{lab}: {n:,} HS tracks; within {W:g} ps of t_HS {100*inV[sel].mean():.2f}%, of t_particle {100*inP[sel].mean():.2f}%;"
          f" with a particle link {100*X['haspart'][sel].mean():.1f}%; |t_particle - t_HS| > 10 ps for "
          f"{100*np.mean(np.abs(X['dv'][sel] - X['dp'][sel]) > 10):.2f}%")
    print(f"   misassigned (>= {args.pull:g} sigma): vs t_HS {100*misV[sel].mean():.2f}%, vs t_particle {100*misP[sel].mean():.2f}%;"
          f" flagged by t_HS only {100*(misV & ~misP)[sel].mean():.2f}%, by t_particle only {100*(misP & ~misV)[sel].mean():.2f}%")

R = S.setup()
cv = S.keep(R.TCanvas("eff", "", 1600, 650))
sel = X["clean"]
for p, (var, edges, xt, logx) in enumerate((("aeta", ETA, "Track |#eta|", False), ("pt", PT, "Track p_{T} [GeV]", True))):
    cv.cd(); S.pad(f"p{p}", 0.5 * p, 0.0, 0.5 * p + 0.5, 1.0, top=0.05, bottom=0.14, left=0.14, right=0.04)
    if logx: R.gPad.SetLogx()
    x = np.clip(X[var][sel], edges[0], edges[-1] * 0.9999)
    idx = np.digitize(x, edges) - 1
    fr = S.keep(R.gPad.DrawFrame(edges[0], 0.6, edges[-1], 1.08))
    S.axes(fr, xt, f"Fraction of HS tracks with |t_{{trk}} #minus t_{{ref}}| < {W:g} ps", size=0.045, ytoff=1.4, xtoff=1.3)
    leg = S.legend(0.18, 0.18, 0.80, 0.32, size=0.038, margin=0.12)
    for good, name, col, mk in ((inV[sel], "t_{ref} = t_{HS} (the vertex)", S.COL["hgtd"], 20),
                                (inP[sel], "t_{ref} = t_{particle} (its production)", S.COL["waves"], 21)):
        k = np.bincount(idx, weights=good, minlength=len(edges) - 1)[:len(edges) - 1]
        n = np.bincount(idx, minlength=len(edges) - 1)[:len(edges) - 1]
        e = k / np.maximum(n, 1); err = np.sqrt(np.clip(e * (1 - e), 0, None) / np.maximum(n, 1))
        xc = 0.5 * (edges[1:] + edges[:-1]) if not logx else np.sqrt(edges[1:] * edges[:-1])
        g = S.style(S.graph(xc, e, err), col, mk, 1, 2, 1.2); g.Draw("P SAME"); leg.AddEntry(g, name, "P")
    leg.Draw()
    S.header(0.18, 0.88, [f"#sqrt{{s}} = 14 TeV, #LT#mu#GT = 200, {args.label}",
                          "HS tracks, valid cleaned HGTD time, 2.4 < |#eta| < 4.0, p_{T} > 1 GeV"], size=0.040)
    R.gPad.RedrawAxis(); S.end_pad()
S.save(cv, args.out)
