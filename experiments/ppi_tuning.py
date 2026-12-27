# Hiệu chỉnh DOT-CCM cho mạng protein (BM3) theo phản biện ICICT. Lưới chỉ gồm các tham số sẵn có của phương pháp;
# cấu hình được chọn bằng kiểm chéo bỏ một mạng (chọn trên 3 mạng, chấm trên mạng còn lại). Kế hoạch: results/ppi_tuning/PLAN.md.
from __future__ import annotations

import argparse
import gzip
import hashlib
import itertools
import json
import sys

import numpy as np

import settings as S
from bench import datasets, jobs, metrics
from experiments import phase2, trees

OUT = S.RESULTS / "ppi_tuning"
DATASET = "test3"
REFS = ("cyc2008", "mips", "sgd")
GRID = {
    "tree": ("ot", "noot"),
    "selection": ("psi", "density"),
    "root_factor": (1.01, 1.05, 1.25),
    "tau_m": (0.2, 0.3, 0.4),
    "min_comm_size": (3, 4, 5),
    "family": ("node", "global"),
    "q": (0.01, 0.05, 0.1),
}
KEYS = tuple(GRID)
V3 = {"tree": "ot", "selection": "psi", "root_factor": 1.05, "tau_m": 0.3, "min_comm_size": 5, "family": "node",
      "q": 0.05}
LABELS = {"tree": "cây", "selection": "chọn tập", "root_factor": "H gốc", "tau_m": "tau", "min_comm_size": "m",
          "family": "họ BH", "q": "q"}


def name_of(c):
    return "%s|%s|r%s|t%s|m%d|%s|q%s" % tuple(c[k] for k in KEYS)


def all_configs():
    return [dict(zip(KEYS, v)) for v in itertools.product(*GRID.values())]


def n_changes(c):
    return sum(c[k] != V3[k] for k in KEYS)


def path(net_id):
    return OUT / "runs" / ("%s.json" % net_id)


def noot_path(net_id):
    return OUT / "trees_noot" / ("%s.json" % net_id)


def covers_path(net_id):
    return OUT / "covers" / ("%s.json.gz" % net_id)


def networks():
    return [d["net_id"] for d in datasets.list_networks(DATASET)]


def references(net_id):
    man = json.loads((S.DATA / datasets.DATA_DIRS[DATASET] / "MANIFEST.json").read_text())
    entry = next(m for m in man["mang"] if m["ten"] == net_id)
    out = {}
    for ref in REFS:
        f = S.DATA / entry["phuc_hop"][ref]["tep"].split("data/kiem_tra_luan_van/", 1)[-1]
        out[ref] = [set(int(x) for x in (c.get("dinh", []) if isinstance(c, dict) else c))
                    for c in json.loads(f.read_text())]
    return out


def digest(cover):
    return hashlib.sha1(json.dumps(sorted(sorted(int(x) for x in c) for c in cover)).encode()).hexdigest()


def dendrograms(g, cfg, net_id):
    import dotccm
    from dotccm.diffusion import Profiles
    prof = Profiles(g, cfg["alpha"], cfg["eps"], cfg["s_max"])
    out = {"ot": trees.dendrogram(trees.load(DATASET, net_id), prof)}
    saved = jobs.read_ok(noot_path(net_id))
    if saved is None:
        t0 = jobs.clock()
        _, _, tree, _ = dotccm.phase_one(g, cfg, transport=False)
        saved = {"status": "ok", "dataset": DATASET, "net_id": net_id, "clock": "CLOCK_MONOTONIC_RAW",
                 "tree_seconds": jobs.clock() - t0, "leaves": [int(x) for x in prof.nodes],
                 "merges": [[int(a), int(b), float(h)] for a, b, h in tree.merges]}
        jobs.write_json(noot_path(net_id), saved)
    out["noot"] = trees.dendrogram(saved, prof)
    return prof, out


def score(final, refs, sub, labeled):
    out = {}
    for ref, truth in refs.items():
        pred = metrics.restrict(final, truth)
        cx = metrics.complex_scores(pred, truth)
        lab = set().union(*truth)
        out[ref] = {k: cx[k] for k in ("mmr", "acc", "frac", "sn", "ppv", "n_pred")}
        out[ref]["coverage"] = len(set().union(*pred)) / len(lab) if pred else 0.0
    projected = [c for c in (set(c) & labeled for c in final) if len(c) >= 2]
    out["cyc2008"]["onmi"] = metrics._metrics(sub, projected, refs["cyc2008"])["onmi_mgh"] if projected else 0.0
    return out


def run_one(net_id):
    S.preload_native_libs()
    import dotccm
    from dotccm import cpoisson
    from dotccm.ccm import CCM
    from dotccm.selection import cover_from_sets, extract_cores, select_density, select_psi
    cfg = dotccm.load_config()
    g0, _ = datasets.load(DATASET, net_id)
    g = dotccm.canonical_graph(g0)
    refs = references(net_id)
    labeled = set().union(*refs["cyc2008"])
    sub = g.subgraph(labeled).copy()
    model = CCM(g)
    W = sum(float(d.get("weight", 1.0)) for _, _, d in g.edges(data=True))
    prof, dends = dendrograms(g, cfg, net_id)
    t0 = jobs.clock()
    pvalues, rows, covers = {}, {}, {}
    rec = {"dataset": DATASET, "net_id": net_id, "status": "ok", "clock": "CLOCK_MONOTONIC_RAW", "kappa": model.kappa}
    for tree, sel, root, tau, m in itertools.product(*(GRID[k] for k in KEYS[:5])):
        nodes = dends[tree].tree_nodes(root, cfg["monotone_heights"])
        pick = select_psi if sel == "psi" else select_density
        selected = [set(nodes[k].members) for k in pick(nodes, g, W)] or [set(g.nodes())]
        cover = cover_from_sets(prof.nodes, prof.signatures, selected, tau, m)
        cores = extract_cores([set(c) for c in cover], [set(s) for s in selected])
        key = tuple(tuple(sorted(c)) for c in cores)
        if key not in pvalues:
            pvalues[key] = dotccm.phase_two_pvalues(g, cores, cfg, model)[:4]
        P, T, E, in_core = pvalues[key]
        for family, q in itertools.product(GRID["family"], GRID["q"]):
            acc = cpoisson.accept(P, E, in_core, family, q, cfg.get("phase2_min_core_edges", 0))
            member = [set(c) for c in cover]
            r, c = np.nonzero(acc)
            adds = [(model.nodes[i], int(j)) for i, j in zip(r, c) if model.nodes[i] not in member[j]]
            for u, j in adds:
                member[j].add(u)
            final = [x for x in member if x]
            conf = dict(zip(KEYS, (tree, sel, root, tau, m, family, q)))
            sha = digest(final)
            covers.setdefault(sha, [sorted(int(x) for x in s) for s in final])
            rows[name_of(conf)] = dict(conf, scores=score(final, refs, sub, labeled), n_selected=len(selected),
                                       n_communities=len(final), added=len(adds), cover_sha1=sha)
            if conf == V3:
                ref = json.loads(phase2.path(DATASET, net_id).read_text())["configs"][phase2.V3]["cover"]
                rec["matches_v3"] = sorted(covers[sha]) == sorted(ref)
    rec.update({"seconds": jobs.clock() - t0, "n_core_sets": len(pvalues), "n_covers": len(covers), "configs": rows})
    covers_path(net_id).parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(covers_path(net_id), "wt") as fh:
        json.dump(covers, fh)
    S.check_local_modules()
    jobs.write_json(path(net_id), rec)
    print("[DONE] %s %.0fs core_sets=%d matches_v3=%s" % (net_id, rec["seconds"], len(pvalues), rec.get("matches_v3")))


def _mean(xs):
    return float(np.mean(xs))


def _pick(names, confs, value, nets):
    return max(names, key=lambda n: (round(_mean([value[n][t] for t in nets]), 12), -n_changes(confs[n]),
                                     -names.index(n)))


def _row(r, ref="cyc2008"):
    s = r["scores"][ref]
    return [s.get("onmi", float("nan")), s["mmr"], s["acc"], s["frac"], s["coverage"]]


def _fmt(xs):
    return " | ".join("%.3f" % x for x in xs)


def _diff(c):
    return ", ".join("%s %s" % (LABELS[k], c[k]) for k in KEYS if c[k] != V3[k]) or "như bài (v3)"


def report():
    import pandas as pd
    nets = networks()
    runs = {n: jobs.read_ok(path(n)) for n in nets}
    missing = [n for n, r in runs.items() if r is None]
    if missing:
        raise SystemExit("Thiếu kết quả: %s" % ", ".join(missing))
    names = [name_of(c) for c in all_configs()]
    confs = {name_of(c): c for c in all_configs()}
    mmr = {n: {t: runs[t]["configs"][n]["scores"]["cyc2008"]["mmr"] for t in nets} for n in names}
    v3 = name_of(V3)
    sc = pd.read_csv(S.RESULTS / "scores.csv")
    cl1 = sc[(sc.dataset == DATASET) & (sc.method == "clusterone") & (sc.convention == "drop")].set_index("net_id")

    L = ["# Hiệu chỉnh DOT-CCM trên mạng protein nấm (BM3)", "",
         "Sinh bằng `python3 -m experiments.ppi_tuning report`. Kế hoạch: `PLAN.md`. Chỉ số theo Bảng 3 của bài: ONMI trên "
         "protein có nhãn, MMR, Acc, Frac, Cov (độ phủ protein có nhãn), tham chiếu CYC2008.", "",
         "Lưới: %d cấu hình (%s)." % (len(names), "; ".join("%s %s" % (LABELS[k], "/".join(str(x) for x in v))
                                                          for k, v in GRID.items())), ""]
    L += ["## Kiểm tái tạo", "",
          "Cấu hình v3 trùng phủ đã lưu của bài: %d/%d mạng." % (sum(bool(runs[t].get("matches_v3")) for t in nets),
                                                               len(nets)),
          "Trung bình v3 (ONMI | MMR | Acc | Frac | Cov): %s (Bảng 3: 0.487 | 0.370 | 0.688 | 0.677 | 0.969)." %
          _fmt(np.mean([_row(runs[t]["configs"][v3]) for t in nets], axis=0)), ""]

    L += ["## Kiểm chéo bỏ một mạng (ước lượng trung thực)", "",
          "Với mỗi mạng: chọn cấu hình có MMR trung bình lớn nhất trên 3 mạng còn lại (hòa: ít thay đổi so với v3), "
          "rồi chấm trên mạng bị bỏ ra.", "",
          "| Mạng bỏ ra | Cấu hình chọn (khác v3) | ONMI | MMR | Acc | Frac | Cov | MMR v3 | MMR ClusterONE |",
          "|---|---|---|---|---|---|---|---|---|"]
    held = []
    for t in nets:
        best = _pick(names, confs, mmr, [x for x in nets if x != t])
        r = _row(runs[t]["configs"][best])
        held.append(r)
        L.append("| %s | %s | %s | %.3f | %.3f |" % (t, _diff(confs[best]), _fmt(r), mmr[v3][t], cl1.loc[t, "cx_mmr"]))
    hm = np.mean(held, axis=0)
    vm = np.mean([_row(runs[t]["configs"][v3]) for t in nets], axis=0)
    L += ["| **trung bình** | | %s | %.3f | %.3f |" % (_fmt(hm), vm[1], cl1["cx_mmr"].mean()), "",
          "MMR kiểm chéo − v3: %+.3f; ONMI kiểm chéo − v3: %+.3f." % (hm[1] - vm[1], hm[0] - vm[0]), ""]

    final = _pick(names, confs, mmr, nets)
    fr = np.mean([_row(runs[t]["configs"][final]) for t in nets], axis=0)
    L += ["## Cấu hình chốt (chọn trên cả 4 mạng)", "",
          "Cấu hình: `%s` (khác v3: %s)." % (final, _diff(confs[final])), "",
          "Điểm trên chính 4 mạng đã dùng để chọn (lạc quan, không dùng làm ước lượng hiệu năng):", "",
          "| Mạng | ONMI | MMR | Acc | Frac | Cov | MMR v3 |", "|---|---|---|---|---|---|---|"]
    for t in nets:
        L.append("| %s | %s | %.3f |" % (t, _fmt(_row(runs[t]["configs"][final])), mmr[v3][t]))
    L += ["| **trung bình** | %s | %.3f |" % (_fmt(fr), vm[1]), "",
          "Tham chiếu khác (không dùng để chọn; phức hợp chồng nhiều với CYC2008), MMR trung bình:", "",
          "| Tham chiếu | v3 | chốt |", "|---|---|---|"]
    for ref in REFS[1:]:
        L.append("| %s | %.3f | %.3f |" % (ref.upper(), _mean([runs[t]["configs"][v3]["scores"][ref]["mmr"] for t in nets]),
                                         _mean([runs[t]["configs"][final]["scores"][ref]["mmr"] for t in nets])))
    L.append("")

    order = sorted(names, key=lambda n: -_mean([mmr[n][t] for t in nets]))
    L += ["## 10 cấu hình đứng đầu theo MMR trung bình (mô tả, trên chính BM3)", "",
          "| Cấu hình | ONMI | MMR | Acc | Frac | Cov |", "|---|---|---|---|---|---|"]
    for n in order[:10]:
        L.append("| `%s` | %s |" % (n, _fmt(np.mean([_row(runs[t]["configs"][n]) for t in nets], axis=0))))
    L += ["", "## Ảnh hưởng từng tham số (MMR trung bình tốt nhất khi cố định giá trị; mô tả)", "",
          "| Tham số | Giá trị: MMR tốt nhất |", "|---|---|"]
    for k in KEYS:
        parts = ["%s: %.3f" % (v, max(_mean([mmr[n][t] for t in nets]) for n in names if confs[n][k] == v))
                 for v in GRID[k]]
        L.append("| %s | %s |" % (LABELS[k], "; ".join(parts)))
    gain = hm[1] - vm[1]
    L += ["", "## Kết luận theo kế hoạch", "",
          ("**Đạt**: MMR kiểm chéo tăng %+.3f ≥ 0,02 so với v3." % gain) if gain >= 0.02 else
          ("**Không đạt**: MMR kiểm chéo tăng %+.3f < 0,02; hiệu chỉnh tham số không cải thiện đáng kể." % gain), ""]
    out = OUT / "REPORT.md"
    out.write_text("\n".join(L), encoding="utf-8")
    print("Đã ghi %s" % out)


# Cấu hình chốt trên BM3 (REPORT.md), chạy lại trên LFR để biết nó có dùng chung được không; chỉ mô tả, không chọn lại.
PPI = {"tree": "ot", "selection": "density", "root_factor": 1.05, "tau_m": 0.4, "min_comm_size": 3, "family": "node",
       "q": 0.1}
LFR_SETS = ("test1", "test2", datasets.LARGE)
LFR_NAMES = {"test1": "BM1", "test2": "BM2", datasets.LARGE: "N = 5000"}


def lfr_path(dataset, net_id):
    return OUT / "lfr" / dataset / ("%s.json" % net_id)


def run_lfr(dataset, net_id):
    S.preload_native_libs()
    import dotccm
    from dotccm import cpoisson
    from dotccm.ccm import CCM
    from dotccm.diffusion import Profiles
    from dotccm.selection import cover_from_sets, extract_cores, select_density, select_psi
    cfg = dotccm.load_config()
    g0, truth = datasets.load(dataset, net_id)
    g = dotccm.canonical_graph(g0)
    model = CCM(g)
    W = sum(float(d.get("weight", 1.0)) for _, _, d in g.edges(data=True))
    prof = Profiles(g, cfg["alpha"], cfg["eps"], cfg["s_max"])
    dend = trees.dendrogram(trees.load(dataset, net_id), prof)
    rec = {"dataset": dataset, "net_id": net_id, "status": "ok", "variants": {}}
    for name, c in (("v3", V3), ("ppi", PPI)):
        t0 = jobs.clock()
        nodes = dend.tree_nodes(c["root_factor"], cfg["monotone_heights"])
        pick = select_psi if c["selection"] == "psi" else select_density
        selected = [set(nodes[k].members) for k in pick(nodes, g, W)] or [set(g.nodes())]
        cover = cover_from_sets(prof.nodes, prof.signatures, selected, c["tau_m"], c["min_comm_size"])
        cores = extract_cores([set(x) for x in cover], [set(s) for s in selected])
        P, T, E, in_core = dotccm.phase_two_pvalues(g, cores, cfg, model)[:4]
        acc = cpoisson.accept(P, E, in_core, c["family"], c["q"], cfg.get("phase2_min_core_edges", 0))
        member = [set(x) for x in cover]
        r, k = np.nonzero(acc)
        adds = [(model.nodes[i], int(j)) for i, j in zip(r, k) if model.nodes[i] not in member[j]]
        n_false = phase2.false_adds(truth, cover, adds)
        for u, j in adds:
            member[j].add(u)
        final = [x for x in member if x]
        rec["variants"][name] = {"added": len(adds), "false_added": n_false, "cover_sha1": digest(final),
                                 "stats": metrics.cover_stats(g, final),
                                 "scores": metrics.evaluate(dataset, g, final, truth), "seconds": jobs.clock() - t0}
        if name == "v3":
            ref = json.loads(phase2.path(dataset, net_id).read_text())["configs"][phase2.V3]["cover"]
            rec["matches_v3"] = sorted(sorted(int(x) for x in s) for s in final) == sorted(ref)
    S.check_local_modules()
    jobs.write_json(lfr_path(dataset, net_id), rec)
    print("[DONE] %s %s matches_v3=%s" % (dataset, net_id, rec["matches_v3"]))


def report_lfr():
    from scipy.stats import wilcoxon
    L = ["# Cấu hình PPI trên LFR (mô tả)", "",
         "Sinh bằng `python3 -m experiments.ppi_tuning report-lfr`. Cấu hình PPI `%s` (chốt trên BM3, xem `REPORT.md`) so với v3, "
         "cùng cây Pha I đã lưu. Không chọn lại gì; chỉ để biết cấu hình PPI có dùng chung cho LFR được không." % name_of(PPI), "",
         "| Bộ | n | khớp phủ v3 | ONMI v3 | ONMI PPI | Chênh | thắng/thua | p (Wilcoxon) | Omega v3 / PPI | ONF1 v3 / PPI | "
         "FDP thêm v3 / PPI |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for ds in LFR_SETS:
        items = datasets.list_networks(ds)
        recs = [(d, jobs.read_ok(lfr_path(ds, d["net_id"]))) for d in items]
        recs = [(d, r) for d, r in recs if r]
        if not recs:
            continue
        by = {}
        for d, r in recs:
            by.setdefault(d["topology_id"], []).append(r)

        def mean(var, key):
            return np.array([np.mean([r["variants"][var]["scores"][key] for r in rs]) for rs in by.values()])
        a, b = mean("v3", "onmi_mgh"), mean("ppi", "onmi_mgh")
        p = wilcoxon(b, a).pvalue if len(a) > 1 and np.any(a != b) else float("nan")
        fdp = []
        for var in ("v3", "ppi"):
            add = sum(r["variants"][var]["added"] for _, r in recs)
            fdp.append(sum(r["variants"][var]["false_added"] for _, r in recs) / add if add else 0.0)
        o = [np.nanmean(mean(v, "omega")) for v in ("v3", "ppi")]
        f = [np.nanmean(mean(v, "onf1")) for v in ("v3", "ppi")]
        L.append("| %s | %d | %d/%d | %.3f | %.3f | %+.3f | %d/%d | %.2g | %.3f / %.3f | %.3f / %.3f | %.3f / %.3f |" % (
            LFR_NAMES[ds], len(a), sum(bool(r.get("matches_v3")) for _, r in recs), len(recs), a.mean(), b.mean(),
            b.mean() - a.mean(), int((b > a).sum()), int((b < a).sum()), p, o[0], o[1], f[0], f[1], fdp[0], fdp[1]))
    L += ["", "BM1: trung bình theo 36 topology (3 chế độ trọng số), như Bảng 1 của bài. FDP thêm: tỉ lệ mức thuộc Pha II thêm sai "
          "(theo `phase2.false_adds`).", ""]
    out = OUT / "LFR.md"
    out.write_text("\n".join(L), encoding="utf-8")
    print("Đã ghi %s" % out)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--lfr", action="store_true")
    ap.add_argument("--rerun", action="store_true")
    a = ap.parse_args(argv)
    if a.lfr:
        todo = [(ds, d["net_id"]) for ds in LFR_SETS for d in datasets.list_networks(ds)
                if a.rerun or not jobs.read_ok(lfr_path(ds, d["net_id"]))]
        jobs.run("experiments.ppi_tuning", [("lfr",) + j for j in todo], workers=a.workers, name="ppi_tuning_lfr",
                 log_of=lambda j: S.LOGS / "ppi_tuning" / "lfr" / j[1] / ("%s.log" % j[2]),
                 heavy=lambda j: j[1] == datasets.LARGE, large_workers=2)
        return
    todo = [(n,) for n in networks() if a.rerun or not jobs.read_ok(path(n))]
    jobs.run("experiments.ppi_tuning", todo, workers=a.workers, name="ppi_tuning",
             log_of=lambda j: S.LOGS / "ppi_tuning" / ("%s.log" % j[0]))


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "one":
        run_one(sys.argv[2])
    elif len(sys.argv) == 5 and sys.argv[1] == "one" and sys.argv[2] == "lfr":
        run_lfr(sys.argv[3], sys.argv[4])
    elif len(sys.argv) == 2 and sys.argv[1] == "report":
        report()
    elif len(sys.argv) == 2 and sys.argv[1] == "report-lfr":
        report_lfr()
    else:
        main()
