"""
Assemble the public package of the paper (code + data) for Zenodo and GitHub.

    python build/make_release.py            copy the files into release/<NAME>/ (same folder layout as this project)
    python build/make_release.py --zip      also write the four zip archives and their checksums into release/

Nothing in the project is moved or deleted: files are only COPIED. The package holds
  code     engine/, build/, paper/ (scripts), contract/, the small tables of sources/, the result files of the paper
  cube     the gridded variables of the three worlds (cube/healpix) and their scaled and whitened form (cube/phase4)
  maps     the rank maps of the 56 targets, the mean maps and one sample of random circles
  figures  the figures of the paper
The raw downloads (about 40 GB of public data), drafts, logs, backups and the copyrighted workshop abstracts stay out.
"""
import fnmatch, glob, hashlib, json, os, shutil, sys, zipfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NAME = "terrestrial-analogue-search-1.0"
OUT = os.path.join(ROOT, "release", NAME)

# part -> list of patterns (relative to the project). '**' is allowed.
PARTS = {
    "code": ["README.md", "CITATION.cff", "LICENSE", "requirements.txt", "SOURCES.md",
             "engine/*.py", "engine/test_results*.json", "build/*.py", "build/*.sh", "contract/**", "paper/*.py", "paper/figures/*.py",
             "sources/*.csv", "sources/mars_ez_2015/figure_centres_v1.csv", "sources/mars_ez_2015/coordinate_check_2026-12-30.md",
             "sources/tier4_catalogues/known_analog_sites_v2.csv", "sources/tier4_catalogues/lunar_analog_sites.csv", "sources/tier4_catalogues/manifest.json",
             "cube/*.json", "paper/results/*.json", "paper/results/*.jsonl",
             "docs/figures/mars_shaded_relief_3840px_az315_alt45_z10.*", "docs/figures/moon_shaded_relief_3840px_az315_alt45_z12.*"],
    "cube": ["cube/healpix/**", "cube/phase4/**"],
    "maps": ["runs/moon_*__all_variables/output.json", "runs/moon_*__all_variables/rank_combined_nside1024.npy",
             "cube/_work/mars_all_zones/standing32.npy", "cube/_work/mars_all_zones/standing.npz",
             "cube/_work/results_mean_rank_moon.npy", "cube/_work/results_mean_rank_mars.npy", "cube/_work/results_sd_rank_moon.npy", "cube/_work/results_sd_rank_mars.npy",
             "cube/_work/results_best1_count_*_all_variables.npy", "cube/_work/results_worst1_count_*_all_variables.npy",
             "cube/_work/target_sample/moon/sample_000.npz", "cube/_work/target_sample/moon/meta.json",
             "cube/_work/target_sample/mars/sample_000.npz", "cube/_work/target_sample/mars/meta.json"],
    "figures": ["paper/figures/**/*.png", "paper/figures/**/*.jpg", "paper/figures/**/*.json"],
}
SKIP = ["*/__pycache__/*", "*.pyc", "*.log", "*.bak", "*/_six_zones/*", "*/_43_zones/*",
        # tools of the hackathon website and its specification document, not of the paper
        "build/spec_rev*.py", "build/explainer_*.py", "build/export_site_assets.py",
        # figures that the paper no longer uses
        "paper/figures/3.3_inputs/targets_moon.png", "paper/figures/3.3_inputs/targets_mars.png", "paper/figures/3.1_search_results/regions/worst_*.png",
        "paper/figures/3.1_search_results/regions/second_*.png", "paper/figures/3.1_search_results/regions/best_*.png", "paper/figures/3.1_search_results/regions/single_gradient/*"]


def files_of(part):
    got = set()
    for pat in PARTS[part]:
        for f in glob.glob(os.path.join(ROOT, pat), recursive=True):
            if os.path.isfile(f):
                rel = os.path.relpath(f, ROOT).replace(os.sep, "/")
                if not any(fnmatch.fnmatch(rel, s) for s in SKIP): got.add(rel)
    return sorted(got)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 22), b""): h.update(blk)
    return h.hexdigest()


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True); summary = {}; listed = {}
    for part in PARTS:
        fl = files_of(part); listed[part] = fl; size = 0
        for rel in fl:
            src, dst = os.path.join(ROOT, rel), os.path.join(OUT, rel); os.makedirs(os.path.dirname(dst), exist_ok=True); size += os.path.getsize(src)
            if not (os.path.exists(dst) and os.path.getsize(dst) == os.path.getsize(src) and int(os.path.getmtime(dst)) == int(os.path.getmtime(src))): shutil.copy2(src, dst)
        summary[part] = dict(files=len(fl), bytes=size); print(f"{part:8s} {len(fl):5d} files  {size / 1e6:9.1f} MB")
    # anything in the package folder that is not on the lists is a leftover of an older build or of a test run
    keep = {f for fl in listed.values() for f in fl} | {"FILES.json"}; extra = []
    for d, _, fs in os.walk(OUT):
        for f in fs:
            rel = os.path.relpath(os.path.join(d, f), OUT).replace(os.sep, "/")
            if rel not in keep: extra.append(rel)
    if extra: print("NOT on the lists (left in place, not zipped):", len(extra), extra[:8])
    json.dump(dict(name=NAME, parts=summary, files=listed), open(os.path.join(OUT, "FILES.json"), "w", encoding="utf-8"), indent=1)
    if "--zip" in sys.argv:                                  # --zip alone: all four archives; --zip code figures: only these
        only = [a for a in sys.argv[sys.argv.index("--zip") + 1:] if a in PARTS] or list(PARTS); sp = os.path.join(ROOT, "release", "SHA256SUMS.txt")
        have = dict(reversed(l.split("  ")) for l in open(sp, encoding="utf-8").read().splitlines()) if os.path.exists(sp) else {}; sums = []
        for part, fl in listed.items():
            if part not in only:
                n = f"{NAME}-{part}.zip"; sums.append(f"{have[n]}  {n}"); continue
            zp = os.path.join(ROOT, "release", f"{NAME}-{part}.zip")
            with zipfile.ZipFile(zp, "w", zipfile.ZIP_DEFLATED, compresslevel=1, allowZip64=True) as z:
                for rel in fl + (["FILES.json"] if part == "code" else []): z.write(os.path.join(OUT, rel), f"{NAME}/{rel}")
            sums.append(f"{sha256(zp)}  {os.path.basename(zp)}"); print(f"{os.path.basename(zp):50s} {os.path.getsize(zp) / 1e6:9.1f} MB")
        open(os.path.join(ROOT, "release", "SHA256SUMS.txt"), "w", encoding="utf-8").write("\n".join(sums) + "\n")
