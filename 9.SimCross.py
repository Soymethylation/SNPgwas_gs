#!/usr/bin/env python3
import csv
import gzip
import subprocess
from tempfile import TemporaryDirectory
from pathlib import Path

import numpy as np

MP = Path("~/cly/Geno/MP").expanduser()
HMP = MP / "Genotype/HMP/MP.diploid.hmp.txt"
VCF = MP / "FQtoVCF/MP_Imp.vcf.gz"
TASSEL = Path("~/cly/software/tassel/run_pipeline.pl").expanduser()
CROSS_LIST = Path("~/cly/Geno/SimCross/simcross.list").expanduser()
OUT = MP / "GS/HSW/SimCross/populations"
N = 500
GENERATION = 7
SEED = 2025
rng = np.random.default_rng(SEED)
rng_fixed = np.random.default_rng(SEED)


def simulate_locus(gt1, gt2, generator=rng, fixed=None):
    gt1, gt2 = (g.upper().replace("/", "").replace("|", "") for g in (gt1, gt2))
    alleles = sorted(set(gt1 + gt2))
    if len(gt1) != 2 or len(gt2) != 2 or not set(alleles) <= set("ACGT") or len(alleles) > 2:
        raise ValueError(f"Invalid parental genotypes: {gt1}, {gt2}")
    if fixed is not None:
        if len(fixed) != 2 or not set(fixed) <= set(alleles):
            raise ValueError(f"Unreachable fixed genotype: {gt1} x {gt2} -> {fixed}")
        return [fixed] * N
    if len(alleles) == 1:
        return [gt1] * N

    a, b = alleles
    dosage = generator.binomial(1, gt1.count(b) / 2, N) + generator.binomial(1, gt2.count(b) / 2, N)
    for _ in range(2, GENERATION + 1):
        dosage = generator.binomial(2, dosage / 2)
    return np.array([a + a, a + b, b + b])[dosage].tolist()


def fixed_markers(path, by_pos):
    fixed = {}
    with path.open() as f:
        for line in f:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            chrom, pos, gt = line.split()
            if pos.lower() in ("pos", "position"):
                continue
            marker = by_pos[(chrom, int(pos))]
            fixed[marker] = "".join(sorted(gt.upper().replace("/", "").replace("|", "")))
    return fixed


def mp_markers():
    meta, markers = [], {}
    with gzip.open(VCF, "rt") as f:
        for line in f:
            if line.startswith(("##fileformat=", "##contig=")):
                meta.append(line.rstrip("\n"))
            elif not line.startswith("#"):
                fields = line.split("\t", 5)[:5]
                markers[fields[2]] = fields
    return meta, markers


def align_vcf(source, target, meta, markers):
    seen = set()
    with source.open() as f, target.open("w") as out:
        out.write("\n".join(meta) + '\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        for line in f:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                out.write(line)
                continue
            row = line.rstrip("\n").split("\t")
            chrom, pos, marker, ref, alt = markers[row[2]]
            codes = {ref: "0", alt: "1"}
            alleles = [row[3], *row[4].split(",")]
            gt_idx = row[8].split(":").index("GT")
            genotypes = ["/".join(sorted(codes[alleles[int(a)]] for a in
                         s.split(":")[gt_idx].replace("|", "/").split("/"))) for s in row[9:]]
            out.write("\t".join([chrom, pos, marker, ref, alt, ".", ".", ".", "GT", *genotypes]) + "\n")
            seen.add(marker)
    if seen != markers.keys():
        raise ValueError("TASSEL VCF does not contain all MP markers")


def main():
    with CROSS_LIST.open(newline="") as f:
        crosses = list(csv.DictReader(f, delimiter="\t"))

    meta, markers = mp_markers()
    by_pos = {(fields[0], int(fields[1])): marker for marker, fields in markers.items()}
    offspring = [f"Offspring_{i}" for i in range(1, N + 1)]
    for row in crosses:
        cross, p1, p2 = row["Cross"], row["P1"], row["P2"]
        folder = OUT / cross
        folder.mkdir(parents=True, exist_ok=True)
        fixed = fixed_markers(CROSS_LIST.parent / row["Fixed"], by_pos)
        for branch, targets, generator in (("random", {}, rng), ("fixed", fixed, rng_fixed)):
            dest = folder / f"{cross}_RILf{GENERATION}_{N}_{branch}.vcf.gz"

            with TemporaryDirectory(dir=folder) as tmp:
                hmp = Path(tmp) / "offspring.hmp.txt"
                vcf = Path(tmp) / "offspring.vcf"
                aligned = Path(tmp) / "aligned.vcf"
                with HMP.open(newline="") as f, hmp.open("w", newline="") as out:
                    reader = csv.reader(f, delimiter="\t")
                    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
                    header = next(reader)
                    i, j = header.index(p1, 11), header.index(p2, 11)
                    writer.writerow(header[:11] + offspring)
                    for site in reader:
                        writer.writerow(site[:11] + simulate_locus(site[i], site[j], generator, targets.get(site[0])))

                subprocess.run(["perl", TASSEL.name, "-Xmx32g", "-maxThreads", "8",
                                "-fork1", "-h", str(hmp), "-export", str(vcf),
                                "-exportType", "VCF"], cwd=TASSEL.parent,
                               stdout=subprocess.DEVNULL, check=True)
                align_vcf(vcf, aligned, meta, markers)
                subprocess.run(["bcftools", "sort", "-Oz", "-o", str(dest), str(aligned)], check=True)
                subprocess.run(["bcftools", "index", "-f", "-t", str(dest)], check=True)


if __name__ == "__main__":
    main()
