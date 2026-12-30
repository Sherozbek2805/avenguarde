"""Optional GPU version of analog_engine.mean_dist (same formula, CuPy on an NVIDIA card).
Used only when the environment variable ANALOG_GPU=1 is set and CuPy can reach the card; otherwise the CPU function is used."""
import os, glob
import numpy as np


def load():
    """Returns the GPU distance function, or None when the GPU cannot be used."""
    try:
        for pat in (os.environ.get("ANALOG_CUDA_BIN", ""), r"D:\subtitles\.venv\Lib\site-packages\nvidia\*\bin"):
            for d in glob.glob(pat) if pat else []:
                os.add_dll_directory(d); os.environ["PATH"] = d + os.pathsep + os.environ["PATH"]
        import cupy as cp
        import gpu_guard
        cp.zeros(1).sum().item()
    except Exception as e:                                   # no card, no CuPy, missing NVIDIA files
        print("GPU not used:", type(e).__name__, str(e)[:120]); return None

    def mean_dist(A, T, chunk=400_000):
        T64 = np.asarray(T, dtype=np.float64); centre = T64.mean(0)
        Tg = cp.asarray(T64 - centre, dtype=cp.float32); cg = cp.asarray(centre, dtype=cp.float32); t2 = (Tg * Tg).sum(1)
        out = np.empty(A.shape[0], dtype=np.float32)
        step = max(1, min(chunk, int(1.5e9 // (4 * max(1, Tg.shape[0])))))      # keeps one block under about 1.5 GB of card memory
        for i in range(0, A.shape[0], step):
            gpu_guard.wait_cool()
            a = cp.asarray(A[i:i + step], dtype=cp.float32) - cg
            d2 = (a * a).sum(1)[:, None] + t2[None, :] - 2.0 * (a @ Tg.T)
            cp.maximum(d2, 0.0, out=d2); cp.sqrt(d2, out=d2)
            out[i:i + step] = cp.asnumpy(d2.mean(1))
        return out

    def general(A, T, agg="mean", metric="l2"):
        """distance from every row of A to the rows of T, joined by mean, median or min; metric l2 (Euclidean) or l1 (Manhattan)"""
        Tg = cp.asarray(T, dtype=cp.float32); t2 = (Tg * Tg).sum(1); out = np.empty(A.shape[0], dtype=np.float32)
        per = 4 * Tg.shape[0] * (Tg.shape[1] if metric == "l1" else 1) * (2 if agg == "median" else 1)
        step = max(1, min(400_000, int(1.2e9 // per)))
        for i in range(0, A.shape[0], step):
            gpu_guard.wait_cool()
            a = cp.asarray(A[i:i + step], dtype=cp.float32)
            if metric == "l1": d = cp.abs(a[:, None, :] - Tg[None, :, :]).sum(2)
            else:
                d = (a * a).sum(1)[:, None] + t2[None, :] - 2.0 * (a @ Tg.T); cp.maximum(d, 0.0, out=d); cp.sqrt(d, out=d)
            r = d.mean(1) if agg == "mean" else d.min(1) if agg == "min" else cp.median(d, axis=1)
            out[i:i + step] = cp.asnumpy(r); del a, d, r
        return out
    mean_dist.general = general
    return mean_dist
