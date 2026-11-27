#!/usr/bin/env python3
import csv
import math
import subprocess
from pathlib import Path

THREADS = 8
DNA_ROOT = Path("~/cly/Geno").expanduser()
ROOT = DNA_ROOT / "MP/GS/HSW"
MP_INPUT = ROOT / "input"
OUT = ROOT / "External"
PHENO_ROOT = Path("~/cly/Pheno").expanduser()
PUBLIC_VCF = Path("~/cly/PublicData/SoyGVD/SoyGVD_ZH13.vcf.gz").expanduser()
BEAGLE = Path("~/cly/software/beagle.29Oct24.c8e.jar").expanduser()
VCF = {
    "VP": DNA_ROOT / "VP/FQtoVCF/VP_Imp.vcf.gz",
    "PubHLJ": PUBLIC_VCF,
    "PubHN": PUBLIC_VCF,
}
PHENO = {p: PHENO_ROOT / f"{p}_HSW.txt" for p in VCF}
PANELS = ("All", "Sig", "Sta")
FLAGS = {"BCpi": ["-BayesCpi"], "ET": ["-ET"], "GBDT": ["-GBDT"],
         "GBLUP(a)": ["-GBLUP", "a"], "GBLUP(ad)": ["-GBLUP", "ad"],
         "GBLUP(d)": ["-GBLUP", "d"], "rrGBLUP": ["-rrBLUP"],
         "SVM": ["-SVM"], "XGB": ["-XGB"]}
NAMES = {"BayesCpi": "BCpi", "GBLUP": "GBLUP(a)", "GBLUP(a)": "GBLUP(a)",
         "GBLUP(ad)": "GBLUP(ad)", "GBLUP(d)": "GBLUP(d)", "rrBLUP": "rrGBLUP",
         **{m: m for m in ("ET", "GBDT", "SVM", "XGB")}}
COLS = ("Backend", "Population", "Panel", "Model", "Line", "N_SNP", "Predicted")


def run(*args, **kwargs):
    subprocess.run([str(x) for x in args], check=True, **kwargs)


def query(*args):
    return subprocess.check_output(["bcftools", "query", *map(str, args)], text=True).splitlines()


def index(vcf):
    run("bcftools", "index", "-f", "-t", vcf)


def write_csv(path, columns, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=columns)
        w.writeheader()
        w.writerows(rows)


def shared(first, second, output, which=1):
    run("bcftools", "isec", "-c", "none", "-n=2", "-w", which,
        "--threads", THREADS, "-Oz", "-o", output, first, second)
    index(output)


def prepare(pop):
    folder = OUT / "input" / pop
    folder.mkdir(parents=True, exist_ok=True)
    with open(PHENO[pop]) as f:
        next(f)
        ids = {line.split()[0] for line in f if line.strip()}
    samples = [s for s in query("-l", VCF[pop]) if s in ids]
    sample_map = {f"VAL_{pop}_{i+1}": s for i, s in enumerate(samples)}
    if not samples:
        raise ValueError(f"No phenotype IDs match {pop} VCF")
    keep = folder / "samples.txt"
    keep.write_text("\n".join(samples) + "\n")
    rename = folder / "sample_names.txt"
    rename.write_text("".join(f"{s}\t{v}\n" for v, s in sample_map.items()))
    write_csv(folder / "sample_map.csv", ("VCF_ID", "Line"),
              ({"VCF_ID": v, "Line": s} for v, s in sample_map.items()))

    mp = MP_INPUT / "All.vcf.gz"
    common = folder / "target_shared.vcf.gz"
    shared(mp, VCF[pop], common, 2)
    selected = folder / "target_samples.vcf.gz"
    run("bcftools", "view", "-S", keep, "--threads", THREADS, "-Oz", "-o", selected, common)
    needs_impute = pop != "VP" and bool(query("-i", "F_MISSING>0", "-f", "%CHROM\t%POS\n", selected))
    if needs_impute:
        imputed = folder / "target_imputed"
        run("java", "-Xmx16g", "-jar", BEAGLE, f"gt={selected}",
            f"out={imputed}", f"nthreads={THREADS}")
        selected = Path(str(imputed) + ".vcf.gz")
    target = folder / "target.vcf.gz"
    run("bcftools", "reheader", "-s", rename, "-o", target, selected)
    index(target)
    train = folder / "MP_shared.vcf.gz"
    shared(mp, target, train)
    if needs_impute:
        aligned = folder / "target_aligned.vcf.gz"
        shared(train, target, aligned, 2)
        target = aligned
    merged = folder / "All.vcf.gz"
    run("bcftools", "merge", "-m", "none", "--threads", THREADS,
        "-Oz", "-o", merged, train, target)
    index(merged)
    for panel in ("Sig", "Sta"):
        shared(merged, MP_INPUT / f"{panel}.vcf.gz", folder / f"{panel}.vcf.gz")
    counts = {p: len(query("-f", "%CHROM\t%POS\n", folder / f"{p}.vcf.gz")) for p in PANELS}
    return sample_map, counts


def predict(pop, panel, sample_map, n_snp):
    folder = OUT / "JX" / pop / panel
    folder.mkdir(parents=True, exist_ok=True)
    vcf = OUT / "input" / pop / f"{panel}.vcf.gz"
    results = []
    for model, flags in FLAGS.items():
        values = {}
        if n_snp:
            dest = folder / model.replace("(", "_").replace(")", "")
            dest.mkdir(exist_ok=True)
            pred = dest / "pred.HSW_BLUP.gs.tsv"
            pred.unlink(missing_ok=True)
            with open(dest / "run.log", "w") as log:
                fit = subprocess.run(["jx", "gs", "-vcf", str(vcf), "-p", str(MP_INPUT / "MP_BLUP.tsv"),
                                      *flags, "-maf", "0", "-geno", "1", "-t", str(THREADS),
                                      "-o", str(dest), "-prefix", "pred"], stdout=log, stderr=subprocess.STDOUT)
            if fit.returncode == 0 and pred.is_file():
                with open(pred, newline="") as f:
                    reader = csv.reader(f, delimiter="\t")
                    header = next(reader, [])
                    j = next((i for i, name in enumerate(header[1:], 1) if NAMES.get(name) == model), None)
                    if j is not None:
                        try:
                            values = {r[0]: float(r[j]) for r in reader if r[0] in sample_map}
                        except (ValueError, IndexError):
                            values = {}
            if set(values) != set(sample_map) or not all(math.isfinite(v) for v in values.values()):
                values = {}
        results.extend(dict(Backend="JX", Population=pop, Panel=panel, Model=model, Line=line,
                            N_SNP=n_snp, Predicted=values.get(vcf_id, "NA"))
                       for vcf_id, line in sample_map.items())
    return results


if __name__ == "__main__":
    (OUT / "JX").mkdir(parents=True, exist_ok=True)
    predictions, summary = [], []
    for pop in VCF:
        sample_map, counts = prepare(pop)
        for panel in PANELS:
            print(pop, panel, counts[panel], flush=True)
            summary.append(dict(Population=pop, Panel=panel, N_SNP=counts[panel], N_target=len(sample_map)))
            predictions.extend(predict(pop, panel, sample_map, counts[panel]))
    write_csv(OUT / "shared_markers.csv", ("Population", "Panel", "N_SNP", "N_target"), summary)
    write_csv(OUT / "JX" / "external_predictions.csv", COLS, predictions)
