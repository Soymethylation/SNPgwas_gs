#!/usr/bin/env python3
import csv
import gzip
import math
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np

NFOLD, NREP, SEED = 10, 500, 20260624
THREADS = 8
DNA_ROOT = Path("~/cly/Geno").expanduser()
PHENO_ROOT = Path("~/cly/Pheno").expanduser()
MP = DNA_ROOT / "MP"
ROOT = MP / "GS/HSW"
VCF = MP / "FQtoVCF/MP_Imp.vcf.gz"
BLUP = PHENO_ROOT / "HSW_Block3_out/05_blup.csv"
QTN_DIR = MP / "GWAS/HSW/QTN_t_test_out"
PANELS = ("All", "Sig", "Sta")
JX_MODELS = ("BCpi", "ET", "GBDT", "GBLUP(a)", "GBLUP(ad)", "GBLUP(d)",
             "rrGBLUP", "SVM", "XGB")
JX_NAMES = {"BayesCpi": "BCpi", "GBLUP": "GBLUP(a)", "GBLUP(a)": "GBLUP(a)",
            "GBLUP(ad)": "GBLUP(ad)", "GBLUP(d)": "GBLUP(d)", "rrBLUP": "rrGBLUP",
            **{m: m for m in ("ET", "GBDT", "SVM", "XGB")}}
METRICS = ("PCC", "R2", "RMSE", "MAE", "R2_predictive")
FOLD_COLS = ("Line", "Model", "Observed", "Predicted")


def read_rows(path, sep="\t"):
    with open(path, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter=sep))


def write_rows(path, columns, rows, sep="\t"):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=columns, delimiter=sep, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)


def nonempty_ids(rows, field):
    return {r[field].strip() for r in rows if r[field].strip()}


def chrom_key(chrom):
    m = re.fullmatch(r"(?:chr|chromosome|gm|s)?0*(\d+)", chrom, re.I)
    return str(int(m.group(1))) if m else chrom.lower()


def vcf_markers(vcf):
    out = subprocess.check_output(["bcftools", "query", "-f", "%CHROM\t%POS\t%ID\t%REF\t%ALT\n", str(vcf)], text=True)
    return [line.split("\t") for line in out.splitlines()]


def resolve_markers(ids, variants):
    by_id = {v[2]: v[2] for v in variants}
    by_pos = {}
    for chrom, pos, snp, ref, alt in variants:
        by_pos.setdefault((chrom_key(chrom), int(pos)), []).append((snp, ref, alt))
    out = {}
    for snp in sorted(ids):
        if snp in by_id:
            out[snp] = by_id[snp]
        else:
            m = re.fullmatch(r"((?:chr|chromosome|gm|s)?\d+)[_:](\d+)(?::([ACGT]):([ACGT]))?", snp, re.I)
            candidates = by_pos.get((chrom_key(m[1]), int(m[2])), []) if m else []
            if m and m[3]:
                candidates = [v for v in candidates if v[1:]==(m[3].upper(), m[4].upper())]
            if len(candidates) != 1:
                raise ValueError(f"QTN absent or ambiguous in retained MP SNPs: {snp}")
            out[snp] = candidates[0][0]
    return out


def run_checked(cmd):
    subprocess.run(list(map(str, cmd)), check=True)


def prepare():
    inp = ROOT / "input"
    inp.mkdir(parents=True, exist_ok=True)
    pheno = {r["Line"].strip(): float(r["BLUP"]) for r in read_rows(BLUP, ",") if r["Trait"] == "HSW"}
    ids = sorted(pheno)
    pheno = {s: pheno[s] for s in ids}
    write_rows(inp / "MP_BLUP.tsv", ("Line", "HSW_BLUP"),
               ({"Line": s, "HSW_BLUP": pheno[s]} for s in ids))
    keep = inp / "MP.samples.txt"
    keep.write_text("\n".join(ids) + "\n")
    all_vcf = inp / "All.vcf.gz"
    run_checked(["bcftools", "view", "-S", keep, "--threads", THREADS, "-Oz", "-o", all_vcf, VCF])

    sig = nonempty_ids(read_rows(QTN_DIR / "Input_QTN.csv", ","), "SNP")
    sta = nonempty_ids(read_rows(QTN_DIR / "Reliable_QTNs.csv", ","), "SNP")
    variants = vcf_markers(all_vcf)
    mapping = resolve_markers(sig | sta, variants)
    write_rows(inp / "QTN_mapping.tsv", ("SNP", "VCF_ID", "Sta"),
               ({"SNP": s, "VCF_ID": m, "Sta": int(s in sta)} for s, m in mapping.items()))
    for panel, qt in (("Sig", sig), ("Sta", sta)):
        marker_file = inp / f"{panel}.extract"
        marker_file.write_text("\n".join(sorted({mapping[s] for s in qt})) + "\n")
        run_checked(["bcftools", "view", "-i", f"ID=@{marker_file}", "--threads", THREADS,
                     "-Oz", "-o", inp / f"{panel}.vcf.gz", all_vcf])
    counts = {"All": len(variants)}
    for panel in PANELS:
        path = inp / f"{panel}.vcf.gz"
        run_checked(["bcftools", "index", "-f", "-t", path])
        if panel != "All":
            counts[panel] = len(vcf_markers(path))

    rng = np.random.default_rng(SEED)
    splits, folds = {}, []
    for rep in range(1, NREP + 1):
        assignment = np.empty(len(ids), dtype=int)
        assignment[rng.permutation(len(ids))] = np.arange(len(ids)) % NFOLD + 1
        for fold in range(1, NFOLD + 1):
            splits[rep, fold] = [s for s, f in zip(ids, assignment) if f == fold]
        folds.extend({"Repeat": rep, "Fold": int(f), "Line": s} for s, f in zip(ids, assignment))
    write_rows(inp / "CV_Folds.tsv", ("Repeat", "Fold", "Line"), folds)
    print(f"Samples: {len(ids)}; SNPs: {counts}")
    return counts, pheno, splits


def fold_file(root, backend, panel, rep, fold):
    return root / backend / panel / f"R{rep:03d}" / f"F{fold:02d}.tsv"


def read_predictions(path):
    found = {}
    for row in read_rows(path):
        found.setdefault(row["Model"], []).append(row)
    return found


def jx_flags(models):
    flags = []
    kernels = [k for m, k in (("GBLUP(a)", "a"), ("GBLUP(ad)", "ad"), ("GBLUP(d)", "d")) if m in models]
    if kernels:
        flags += ["-GBLUP", *kernels]
    for model, flag in (("BCpi", "-BayesCpi"), ("ET", "-ET"), ("GBDT", "-GBDT"),
                        ("rrGBLUP", "-rrBLUP"), ("SVM", "-SVM"), ("XGB", "-XGB")):
        if model in models:
            flags.append(flag)
    return flags


def run_jx_fold(panel, rep, fold, pheno, test_ids):
    path = fold_file(ROOT, "JX", panel, rep, fold)
    path.parent.mkdir(parents=True, exist_ok=True)
    found = {}
    test_set = set(test_ids)
    with tempfile.TemporaryDirectory(prefix=f"jx_{panel}_{rep}_{fold}_", dir=ROOT / "work") as td:
        tmp = Path(td)
        train_path = tmp / "train.tsv"
        write_rows(train_path, ("Line", "HSW_BLUP"), ({"Line": s, "HSW_BLUP": v} for s, v in pheno.items() if s not in test_set))

        def fit(models, label):
            target = tmp / label
            target.mkdir()
            log = target / "run.log"
            cmd = ["jx", "gs", "-vcf", str(ROOT / "input" / f"{panel}.vcf.gz"),
                   "-p", str(train_path), *jx_flags(models), "-maf", "0", "-geno", "1",
                   "-t", str(THREADS), "-o", str(target), "-prefix", "pred"]
            with open(log, "w") as out:
                code = subprocess.run(cmd, stdout=out, stderr=subprocess.STDOUT).returncode
            prediction = target / "pred.HSW_BLUP.gs.tsv"
            if prediction.is_file():
                with open(prediction, encoding="utf-8-sig", newline="") as f:
                    reader = csv.reader(f, delimiter="\t")
                    head = next(reader, [])
                    rows = list(reader)
                for idx, col in enumerate(head[1:], start=1):
                    model = JX_NAMES.get(col)
                    if model not in models:
                        continue
                    try:
                        values = {row[0]: float(row[idx]) for row in rows}
                        if len(rows) != len(test_ids) or set(values) != test_set or not all(math.isfinite(v) for v in values.values()):
                            continue
                        found[model] = [{"Line": s, "Model": model, "Observed": pheno[s], "Predicted": values[s]} for s in test_ids]
                    except (ValueError, IndexError):
                        continue
            if code or any(m not in found for m in models):
                shutil.copyfile(log, path.with_suffix(f".{label}.failed.log"))

        fit(JX_MODELS, "batch")
        remaining = [m for m in JX_MODELS if m not in found]
        for i, model in enumerate(remaining):
            fit([model], f"retry_{i+1}")
        write_rows(path, FOLD_COLS, [row for m in JX_MODELS for row in found.get(m, [])])
    if len(found) != len(JX_MODELS):
        print(f"Incomplete: {panel} R{rep:03d} F{fold:02d}: {[m for m in JX_MODELS if m not in found]}", flush=True)
    return len(found) == len(JX_MODELS)


def evaluate(y, p):
    y, p = np.asarray(y, float), np.asarray(p, float)
    err = p-y
    r = float(np.corrcoef(y, p)[0, 1]) if np.ptp(y)>0 and np.ptp(p)>0 and len(y)>=3 else math.nan
    sst = np.sum((y-y.mean())**2)
    return dict(PCC=r, R2=r*r, RMSE=float(np.sqrt(np.mean(err**2))), MAE=float(np.mean(np.abs(err))),
                R2_predictive=float(1-np.sum(err**2)/sst) if sst>0 else math.nan)


def bootstrap(y, p, indices):
    yb, pb = y[indices], p[indices]
    dy, dp = yb-yb.mean(1, keepdims=True), pb-pb.mean(1, keepdims=True)
    sst, ssp = np.sum(dy**2, axis=1), np.sum(dp**2, axis=1)
    e = pb-yb
    with np.errstate(invalid="ignore", divide="ignore"):
        r = np.sum(dy*dp, axis=1)/np.sqrt(sst*ssp)
        r2pred = 1-np.sum(e**2, axis=1)/sst
    r[(np.ptp(yb,axis=1)==0) | (np.ptp(pb,axis=1)==0)] = np.nan
    r2pred[np.ptp(yb,axis=1)==0] = np.nan
    vals = dict(PCC=np.clip(r, -1, 1), R2=np.clip(r, -1, 1)**2,
                RMSE=np.sqrt(np.mean(e**2, axis=1)), MAE=np.mean(np.abs(e), axis=1), R2_predictive=r2pred)
    return {k: tuple(np.quantile(v[np.isfinite(v)], [0.025, 0.975])) if np.isfinite(v).any() else (math.nan, math.nan)
            for k, v in vals.items()}


def collect(counts, pheno):
    root, backend, panels = ROOT, "JX", PANELS
    output = root / backend
    output.mkdir(parents=True, exist_ok=True)
    models = JX_MODELS
    ids = list(pheno)
    y = np.array([pheno[s] for s in ids], float)
    index = {s: i for i, s in enumerate(ids)}
    boot_idx = np.random.default_rng(SEED).integers(0, len(ids), size=(10000, len(ids)))
    summary, fold_metrics, repeat_metrics = [], [], []
    pred_path = output / "predictions.tsv.gz"
    with gzip.open(pred_path.with_name(pred_path.name + ".tmp"), "wt", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=("Backend", "Panel", "Repeat", "Fold", *FOLD_COLS), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for panel in panels:
            cumulative = {m: np.zeros(len(ids)) for m in models}
            by_rep = {m: [] for m in models}
            complete_folds = {m: 0 for m in models}
            for rep in range(1, NREP+1):
                by_fold = {m: np.full(len(ids), np.nan) for m in models}
                for fold in range(1, NFOLD+1):
                    found = read_predictions(fold_file(root, backend, panel, rep, fold))
                    for m, rows in found.items():
                        complete_folds[m] += 1
                        p = np.array([float(row["Predicted"]) for row in rows])
                        o = np.array([float(row["Observed"]) for row in rows])
                        by_fold[m][[index[row["Line"]] for row in rows]] = p
                        common = dict(Backend=backend, Panel=panel, Repeat=rep, Fold=fold)
                        writer.writerows({**common, **row} for row in rows)
                        fold_metrics.append({**common, "Model": m, "N_sample": len(rows), **evaluate(o, p)})
                for m, p in by_fold.items():
                    if np.isfinite(p).all():
                        v = evaluate(y, p)
                        cumulative[m] += p
                        by_rep[m].append(v)
                        repeat_metrics.append(dict(Backend=backend, Panel=panel, Model=m, Repeat=rep, N_sample=len(ids), **v))
            for m in models:
                reps = by_rep[m]
                nr = len(reps)
                row = dict(Backend=backend, Panel=panel, Model=m, N_sample=len(ids), N_SNP=counts[panel],
                           N_fold=NFOLD, N_repeat=NREP, N_fold_complete=complete_folds[m], N_repeat_complete=nr,
                           Complete=nr==NREP)
                g = evaluate(y, cumulative[m]/nr) if nr else {k: math.nan for k in METRICS}
                ci = bootstrap(y, cumulative[m]/nr, boot_idx) if nr else {k: (math.nan, math.nan) for k in METRICS}
                for k in METRICS:
                    z = np.array([r[k] for r in reps], float)
                    z = z[np.isfinite(z)]
                    row.update({f"{k}_Global": g[k], f"{k}_CI95_Lower": ci[k][0], f"{k}_CI95_Upper": ci[k][1],
                                f"{k}_Mean": float(z.mean()) if z.size else math.nan,
                                f"{k}_SD": float(z.std(ddof=1)) if z.size>1 else math.nan,
                                f"{k}_Repeat_N": len(z)})
                summary.append(row)
    pred_path.with_name(pred_path.name + ".tmp").replace(pred_path)
    write_rows(output / "metrics_by_fold.csv", ("Backend", "Panel", "Repeat", "Fold", "Model", "N_sample", *METRICS), fold_metrics, ",")
    write_rows(output / "metrics_by_repeat.csv", ("Backend", "Panel", "Model", "Repeat", "N_sample", *METRICS), repeat_metrics, ",")
    write_rows(output / "final_results.csv", list(summary[0]), summary, ",")
    print(f"{backend}: {sum(r['Complete'] for r in summary)}/{len(summary)} model-panel combinations complete.")


def main():
    counts, pheno, splits = prepare()
    (ROOT / "work").mkdir(exist_ok=True)
    n_ok = 0
    for panel in PANELS:
        for rep in range(1, NREP+1):
            for fold in range(1, NFOLD+1):
                n_ok += run_jx_fold(panel, rep, fold, pheno, splits[rep, fold])
            print(f"{panel} R{rep:03d}/{NREP}", flush=True)
    collect(counts, pheno)
    if n_ok != len(PANELS)*NREP*NFOLD:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
