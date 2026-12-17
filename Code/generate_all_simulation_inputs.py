import os
import math
import random
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.join(HERE, "all_simulation_inputs")

LOCI = ["Aalbmic16", "Aalbmic3", "Aalbmic5", "Aalbmic9"]
POP_AF = {
    "Aalbmic16": [("241", 0.2478), ("244", 0.5242), ("248", 0.0761), ("250", 0.0449), ("254", 0.1070)],
    "Aalbmic3":  [("207", 0.1210), ("210", 0.3454), ("213", 0.1366), ("216", 0.3692), ("226", 0.0278)],
    "Aalbmic5":  [("187", 0.0704), ("190", 0.4974), ("193", 0.4322)],
    "Aalbmic9":  [("133", 0.0609), ("136", 0.4278), ("139", 0.0884), ("142", 0.0585), ("145", 0.3645)],
}

TARGET_RSKEW = {
    "Rskew0": 0.0,
    "Rskew01": 0.1,
    "Rskew02": 0.2,
    "Rskew03": 0.3,
    "RskewC2real": 0.1568,   # observed mean Rskew, COLONY2
    "RskewG3real": 0.2127,   # observed mean Rskew, GERUD3 
}


def father_shares_beta(K, beta):
    w = [(1 - beta) * beta ** i for i in range(K)]
    s = sum(w)
    return [x / s for x in w]


def rskew_of_shares(shares):
    K = len(shares)
    neff = 1.0 / sum(p ** 2 for p in shares)
    return 1 - neff / K


def shares_for_target_rskew(K, target_rskew):
    """K-length share vector (descending) whose theoretical Rskew equals
    target_rskew exactly, via the geometric-decay family. K=1 is always [1.0]."""
    if K == 1:
        return [1.0]
    if target_rskew <= 1e-9:
        return [1.0 / K] * K

    def f(beta):
        return rskew_of_shares(father_shares_beta(K, beta)) - target_rskew

    beta = brentq(f, 1e-6, 1 - 1e-6, xtol=1e-10)
    return father_shares_beta(K, beta)

def alloc_offspring(N, shares):
    """Deterministic proportional allocation of N offspring among K fathers.
    Every father gets >=1 offspring."""
    K = len(shares)
    raw = [N * s for s in shares]
    base = [max(1, math.floor(r)) for r in raw]
    while sum(base) > N:
        i = max((j for j in range(K) if base[j] > 1), key=lambda j: base[j])
        base[i] -= 1
    remainder = N - sum(base)
    fracs = sorted(range(K), key=lambda j: (raw[j] - math.floor(raw[j])), reverse=True)
    i = 0
    while remainder > 0:
        base[fracs[i % K]] += 1
        remainder -= 1
        i += 1
    return base


def locus_cum_freqs(af_table, locus):
    alleles, freqs = zip(*af_table[locus])
    s = sum(freqs)
    return alleles, [f / s for f in freqs]


def draw_allele_dict(af_table, locus, rng):
    alleles, freqs = locus_cum_freqs(af_table, locus)
    r = rng.random()
    c = 0.0
    for a, f in zip(alleles, freqs):
        c += f
        if r <= c:
            return a
    return alleles[-1]


def draw_genotype_dict(af_table, rng):
    """Used for GERUD3's ab-separated input.txt format."""
    return {locus: (draw_allele_dict(af_table, locus, rng), draw_allele_dict(af_table, locus, rng)) for locus in LOCI}


def draw_allele_list_named(af_table, locus, rng):
    alleles, freqs = locus_cum_freqs(af_table, locus)
    r = rng.random()
    c = 0.0
    for a, f in zip(alleles, freqs):
        c += f
        if r <= c:
            return int(a)
    return int(alleles[-1])


def draw_genotype_list_named(af_table, rng):
    """Used by the COLONY2 family-test and K1 .dat files."""
    g = []
    for locus in LOCI:
        g.append(draw_allele_list_named(af_table, locus, rng))
        g.append(draw_allele_list_named(af_table, locus, rng))
    return g


def mendelian_offspring_list(father_list, mother_list, rng):
    g = []
    for locus in range(len(LOCI)):
        fa = father_list[2 * locus + rng.randint(0, 1)]
        ma = mother_list[2 * locus + rng.randint(0, 1)]
        g.append(fa)
        g.append(ma)
    return g


def mendelian_offspring_dict(father_g, mother_g, rng):
    g = {}
    for locus in LOCI:
        fa = father_g[locus][rng.randint(0, 1)]
        ma = mother_g[locus][rng.randint(0, 1)]
        g[locus] = (fa, ma)
    return g

ALLELE_FREQ_CODED = [
    [0.2478, 0.5242, 0.0761, 0.0449, 0.1070],   # Aalbmic16
    [0.1210, 0.3454, 0.1366, 0.3692, 0.0278],   # Aalbmic3
    [0.0704, 0.4974, 0.4322],                    # Aalbmic5
    [0.0609, 0.4278, 0.0884, 0.0585, 0.3645],   # Aalbmic9
]
ALLELE_FREQ_CODED = [[v / sum(row) for v in row] for row in ALLELE_FREQ_CODED]


def draw_allele_coded(locus_idx, rng):
    freqs = ALLELE_FREQ_CODED[locus_idx]
    r = rng.random()
    c = 0.0
    for a, f in enumerate(freqs, start=1):
        c += f
        if r <= c:
            return a
    return len(freqs)


def draw_genotype_coded(rng):
    g = []
    for locus_idx in range(4):
        g.append(draw_allele_coded(locus_idx, rng))
        g.append(draw_allele_coded(locus_idx, rng))
    return g

def write_gerud3_input(path, freq_path, mother, offspring_rows, write_freq_file=True):
    """input.txt (+ freq.txt) writer, verified byte-identical across
    gen_gerud3_all.py and gen_gerud3_k1.py."""
    if write_freq_file:
        with open(freq_path, "w") as f:
            f.write(f"{len(LOCI)} loci\n")
            for l in LOCI:
                f.write(f"!{l}\n")
                for allele, freq in POP_AF[l]:
                    f.write(f"{allele} {freq}\n")

    def gtype_str(g):
        return "\t".join(f"{g[l][0]}/{g[l][1]}" for l in LOCI)

    N = len(offspring_rows)
    with open(path, "w") as f:
        f.write("Known Mother\n")
        f.write(f"{N} Embryos\n")
        f.write(f"{len(LOCI)} Loci\n")
        f.write("\t" + "\t".join(f"!{l}" for l in LOCI) + "\n")
        f.write(f"Mom\t{gtype_str(mother)}\n")
        for oid, kid in enumerate(offspring_rows, start=1):
            f.write(f"Emb{oid}\t{gtype_str(kid)}\n")


def write_colony2_dat(out_path, name, seed, n_offspring, offspring_rows,
                      mother_genotypes, decoy_genotypes, known_mother_rows):
    """COLONY2 .dat writer"""
    n_mothers = len(mother_genotypes)
    lines = []
    lines.append(f"{name:<30} !C, Dataset name, Length<51")
    lines.append(f"{name:<30} !C, Main output file name, Length<21")
    lines.append(f"{n_offspring:>10}                    !I, Number of offspring in the sample")
    lines.append(f"{4:>10}                    !I, Number of loci")
    lines.append(f"{seed:>10}                    !I, Seed for random number generator")
    lines.append(f"{1:>10}                    !B, 0/1=N/Y for updating allele frequency")
    lines.append(f"{2:>10}                    !I, 1/2=Monoecious/Dioecious")
    lines.append(f"{0:>10}                    !B, 1/0=Y/N allow inbreeding")
    lines.append(f"{0:>10}                    !B, 0/1=Diploid species/HaploDiploid species")
    lines.append(f"{1:>5}{0:>5}                    !B, 0/1=Polygamy/Monogamy for males & females")
    lines.append(f"{0:>10}                         !B, 0/1=Clone inference =No/Yes")
    lines.append(f"{1:>10}                         !B, 0/1=Scale full sibship=No/Yes")
    lines.append(f"{0:>3}{0.00:>8.2f}{0.00:>8.2f}           !I,R,R : sibship size prior")
    lines.append(f"{0:>10}                    !B, 0/1=Unknown/Known population allele frequency")
    lines.append(f"{3:>10}                    !I, Number of runs")
    lines.append(f"{2:>10}                    !I, Run length, 0/1/2/3/4 = Very Short/Short/Medium/Long/Very Long")
    lines.append(f"{0:>10}                    !B, 0/1=Monitor by #Iterate/#seconds")
    lines.append(f"{10000:>10}                    !I, Monitor interval in Iterate#/Seconds")
    lines.append(f"{0:>10}                    !B, 0/1=Windows DOS/GUI execution")
    lines.append(f"{2:>10}                    !I, 0/1/2=PairScore/Full likelihood method/Combined Method")
    lines.append(f"{1:>10}                    !I, 0/1/2/3=Very-low/Low/Medium/high precision with Fulllikelihood")
    lines.append("Mk1,Mk2,Mk3,Mk4")
    lines.append("0,0,0,0")
    lines.append("0.0000,0.0000,0.0000,0.0000")
    lines.append("0.0000,0.0000,0.0000,0.0000")
    for off_id, g in offspring_rows:
        lines.append(off_id + "," + ",".join(str(x) for x in g))
    lines.append("")
    lines.append(f"{0.5:>10.6f}{0.5:>10.6f}  !Prob that the dad & mum of an offspring included in candidates")
    lines.append(f"{0:>10}{2 * n_mothers:>10}  !# candidate males & females")
    lines.append("")
    lines.append("")
    for i in range(1, n_mothers + 1):
        g = mother_genotypes[i - 1]
        lines.append(f"F{i}," + ",".join(str(x) for x in g))
    for i in range(n_mothers + 1, 2 * n_mothers + 1):
        g = decoy_genotypes[i - n_mothers - 1]
        lines.append(f"f{i}," + ",".join(str(x) for x in g))
    lines.append("")
    lines.append("")
    lines.append(f"{0:>10}{4:>10}         !# offspring with known father")
    lines.append("")
    lines.append(f"{n_offspring:>10}{4:>10}         !# offspring with known mother")
    for off_id, mum_id in known_mother_rows:
        lines.append(f"{off_id},{mum_id}")
    lines.append("")
    lines.append(f"{0:>5}                       !# known paternal sibships")
    lines.append("")
    lines.append(f"{0:>5}                       !# known maternal sibships")
    lines.append("")
    lines.append(f"{0:>5}                       !# offspring with known excluded candidates as father")
    lines.append("")
    lines.append(f"{0:>5}                       !# offspring with known excluded candidates as mather")
    lines.append("")
    lines.append(f"{0:>5}                       !# offspring with known excluded faternal sibships")
    lines.append("")
    lines.append(f"{0:>5}                       !# offspring with known excluded maternal sibships")

    text = "\r\n".join(lines) + "\r\n"
    with open(out_path, "w", newline="") as f:
        f.write(text)

GERUD3_FAMILIES_INFORMATIVE = {
    "58": {"K": 2, "N": 40, "rskew": 0.0000},
    "66": {"K": 6, "N": 80, "rskew": 0.2488},
}
GERUD3_FAMILY_N_REPS = 108
RUN_GERUD3_FAMILY_RECONSTRUCTION = False


def generate_main_grid_colony2(out_root=None, n_reps=108):
    out_root = out_root or os.path.join(OUT_ROOT, "analysis1_main_grid", "colony2")
    N_LIST = [10, 25, 50, 100]
    K_LIST = [2, 3, 4, 5, 6]
    cells = [(N, K) for N in N_LIST for K in K_LIST]
    manifest = []
    for i, (tag, target_rskew) in enumerate(TARGET_RSKEW.items()):
        beta_idx = 1 + i
        for rep in range(1, n_reps + 1):
            seed = 1000 * beta_idx + rep
            rng = random.Random(seed)
            n_mothers = len(cells)

            mother_genotypes = [draw_genotype_coded(rng) for _ in range(n_mothers)]
            total_fathers = sum(K for _, K in cells)
            father_genotypes = [draw_genotype_coded(rng) for _ in range(total_fathers)]
            decoy_genotypes = [draw_genotype_coded(rng) for _ in range(n_mothers)]

            offspring_rows, known_mother_rows = [], []
            father_global = 0
            for cell_idx, (N, K) in enumerate(cells):
                mother_idx = cell_idx + 1
                shares = shares_for_target_rskew(K, target_rskew)
                counts = alloc_offspring(N, shares)
                mother_g = mother_genotypes[cell_idx]
                for k_i in range(K):
                    father_global += 1
                    father_g = father_genotypes[father_global - 1]
                    for off_i in range(1, counts[k_i] + 1):
                        off_id = f"M{father_global}F{mother_idx}C{off_i}"
                        g = mendelian_offspring_list(father_g, mother_g, rng)
                        offspring_rows.append((off_id, g))
                        known_mother_rows.append((off_id, f"F{mother_idx}"))

            name = f"{tag}_rep{rep}"
            d = os.path.join(out_root, tag, f"rep{rep}")
            os.makedirs(d, exist_ok=True)
            out_path = os.path.join(d, "colony2.dat")
            write_colony2_dat(out_path, name, seed, len(offspring_rows), offspring_rows,
                               mother_genotypes, decoy_genotypes, known_mother_rows)
            manifest.append((tag, rep, seed, out_path))
    return manifest


def generate_main_grid_gerud3(out_root=None, n_reps=108):
    out_root = out_root or os.path.join(OUT_ROOT, "analysis1_main_grid", "gerud3")
    NS = [10, 25, 50, 100]
    KS = [2, 3, 4, 5, 6]
    SEED_BASE = 200000
    manifest = []
    for scen, target_rskew in TARGET_RSKEW.items():
        for N in NS:
            for K in KS:
                shares = shares_for_target_rskew(K, target_rskew)
                cell_dir = os.path.join(out_root, scen, f"N{N}_K{K}")
                os.makedirs(cell_dir, exist_ok=True)
                for it in range(n_reps):
                    seed = SEED_BASE + hash((scen, N, K, it)) % 1_000_000
                    rng = random.Random(seed)
                    mother = draw_genotype_dict(POP_AF, rng)
                    fathers = [draw_genotype_dict(POP_AF, rng) for _ in range(K)]
                    counts = alloc_offspring(N, shares)
                    d = os.path.join(cell_dir, f"iter{it}")
                    os.makedirs(d, exist_ok=True)
                    offspring_rows = []
                    for fi, dad in enumerate(fathers):
                        for _ in range(counts[fi]):
                            offspring_rows.append(mendelian_offspring_dict(dad, mother, rng))
                    write_gerud3_input(os.path.join(d, "input.txt"), os.path.join(cell_dir, "freq.txt"),
                                       mother, offspring_rows, write_freq_file=not os.path.exists(os.path.join(cell_dir, "freq.txt")))
                    manifest.append((scen, N, K, it, d))
    return manifest


def generate_k1_colony2(out_root=None, n_reps=108):
    out_root = out_root or os.path.join(OUT_ROOT, "analysis2_k1", "colony2")
    NS = [10, 25, 50, 100]
    SEED_BASE = 400000
    manifest = []
    for rep in range(1, n_reps + 1):
        seed = SEED_BASE + rep
        rng = random.Random(seed)
        n_mothers = len(NS)
        mother_genotypes = [draw_genotype_list_named(POP_AF, rng) for _ in NS]
        father_genotypes = [draw_genotype_list_named(POP_AF, rng) for _ in NS]
        decoy_genotypes = [draw_genotype_list_named(POP_AF, rng) for _ in range(n_mothers)]

        offspring_rows, known_mother_rows = [], []
        for cell_idx, N in enumerate(NS):
            mother_idx = cell_idx + 1
            mother_g = mother_genotypes[cell_idx]
            father_g = father_genotypes[cell_idx]
            father_global = mother_idx
            for off_i in range(1, N + 1):
                off_id = f"M{father_global}F{mother_idx}C{off_i}"
                g = mendelian_offspring_list(father_g, mother_g, rng)
                offspring_rows.append((off_id, g))
                known_mother_rows.append((off_id, f"F{mother_idx}"))

        name = f"k1_rep{rep}"
        d = os.path.join(out_root, f"rep{rep}")
        os.makedirs(d, exist_ok=True)
        out_path = os.path.join(d, "colony2.dat")
        write_colony2_dat(out_path, name, seed, len(offspring_rows), offspring_rows,
                           mother_genotypes, decoy_genotypes, known_mother_rows)
        manifest.append((rep, seed, out_path))
    return manifest


def generate_k1_gerud3(out_root=None, n_reps=108):
    out_root = out_root or os.path.join(OUT_ROOT, "analysis2_k1", "gerud3")
    NS = [10, 25, 50, 100]
    SEED_BASE = 300000
    manifest = []
    for N in NS:
        cell_dir = os.path.join(out_root, f"N{N}_K1")
        os.makedirs(cell_dir, exist_ok=True)
        for it in range(n_reps):
            seed = SEED_BASE + hash((N, it)) % 1_000_000
            rng = random.Random(seed)
            mother = draw_genotype_dict(POP_AF, rng)
            father = draw_genotype_dict(POP_AF, rng)
            d = os.path.join(cell_dir, f"iter{it}")
            os.makedirs(d, exist_ok=True)
            offspring_rows = [mendelian_offspring_dict(father, mother, rng) for _ in range(N)]
            write_gerud3_input(os.path.join(d, "input.txt"), os.path.join(cell_dir, "freq.txt"),
                                mother, offspring_rows, write_freq_file=not os.path.exists(os.path.join(cell_dir, "freq.txt")))
            manifest.append((N, it, d))
    return manifest

COLONY2_FAMILIES = {
    "17": {"K": 4, "N": 139, "rskew": 0.2832},
    "28": {"K": 5, "N": 48,  "rskew": 0.1887},
    "58": {"K": 2, "N": 40,  "rskew": 0.0000},
    "66": {"K": 6, "N": 80,  "rskew": 0.2488},
    "8":  {"K": 5, "N": 66,  "rskew": 0.0632},
}



def parse_family_af_positional(path):
    blocks = []
    cur = None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.lower().startswith("4 loci"):
                continue
            if line.startswith("!"):
                if cur is not None:
                    blocks.append(cur)
                cur = []
                continue
            parts = line.split()
            if len(parts) == 2 and cur is not None:
                allele, freq = parts
                cur.append((allele, float(freq)))
    if cur is not None:
        blocks.append(cur)
    assert len(blocks) == 4, f"{path}: expected 4 loci blocks, got {len(blocks)}"
    return {locus: block for locus, block in zip(LOCI, blocks)}


def load_families_af(drive_4loci_dir):
    """drive_4loci_dir: path to GERUD/GERUD_input/4_loci/ (NOT the stale
    hardcoded /mnt/user-data/uploads/... path baked into the original
    fam_af.py -- pass the real current location explicitly)."""
    return {
        fam: parse_family_af_positional(os.path.join(drive_4loci_dir, f"Allele_freq_f{fam}.txt"))
        for fam in COLONY2_FAMILIES
    }


def generate_family_colony2(families_af, out_root=None, n_reps=108):
    out_root = out_root or os.path.join(OUT_ROOT, "analysis3_family", "colony2")
    SEED_BASE = 90000
    cells = []  # (scenario_name, N, K, shares, af_table)
    for fam, info in COLONY2_FAMILIES.items():
        K, N, target_rskew = info["K"], info["N"], info["rskew"]
        shares = shares_for_target_rskew(K, target_rskew)
        for af_tag, af_table in [("popAF", POP_AF), ("famAF", families_af[fam])]:
            cells.append((f"fam{fam}_{af_tag}", N, K, shares, af_table))

    manifest = []
    for rep in range(1, n_reps + 1):
        seed = SEED_BASE + rep
        rng = random.Random(seed)
        n_mothers = len(cells)

        mother_genotypes = [draw_genotype_list_named(af, rng) for (_, N, K, shares, af) in cells]
        father_genotypes, father_idx_by_cell = [], []
        fi = 0
        for (_, N, K, shares, af) in cells:
            idxs = []
            for _ in range(K):
                father_genotypes.append(draw_genotype_list_named(af, rng))
                idxs.append(fi)
                fi += 1
            father_idx_by_cell.append(idxs)
        decoy_genotypes = [draw_genotype_list_named(POP_AF, rng) for _ in range(n_mothers)]

        offspring_rows, known_mother_rows = [], []
        for cell_idx, (scenario, N, K, shares, af) in enumerate(cells):
            mother_idx = cell_idx + 1
            counts = alloc_offspring(N, shares)
            mother_g = mother_genotypes[cell_idx]
            idxs = father_idx_by_cell[cell_idx]
            for k_i in range(K):
                father_global = idxs[k_i] + 1
                father_g = father_genotypes[idxs[k_i]]
                for off_i in range(1, counts[k_i] + 1):
                    off_id = f"M{father_global}F{mother_idx}C{off_i}"
                    g = mendelian_offspring_list(father_g, mother_g, rng)
                    offspring_rows.append((off_id, g))
                    known_mother_rows.append((off_id, f"F{mother_idx}"))

        name = f"famtest_rep{rep}"
        d = os.path.join(out_root, f"rep{rep}")
        os.makedirs(d, exist_ok=True)
        out_path = os.path.join(d, "colony2.dat")
        write_colony2_dat(out_path, name, seed, len(offspring_rows), offspring_rows,
                           mother_genotypes, decoy_genotypes, known_mother_rows)
        manifest.append((rep, seed, out_path))
    return manifest, cells

def generate_family_gerud3_reconstruction(families_af, out_root=None, n_reps=GERUD3_FAMILY_N_REPS):
    out_root = out_root or os.path.join(OUT_ROOT, "analysis3_family", "gerud3_RECONSTRUCTION_not_original")
    SEED_BASE = 500000
    manifest = []
    for fam, info in GERUD3_FAMILIES_INFORMATIVE.items():
        K, N, target_rskew = info["K"], info["N"], info["rskew"]
        shares = shares_for_target_rskew(K, target_rskew)
        for af_tag, af_table in [("popAF", POP_AF), ("famAF", families_af[fam])]:
            cell_dir = os.path.join(out_root, f"fam{fam}_{af_tag}")
            os.makedirs(cell_dir, exist_ok=True)
            for it in range(n_reps):
                seed = SEED_BASE + hash((fam, af_tag, it)) % 1_000_000
                rng = random.Random(seed)
                mother = draw_genotype_dict(af_table, rng)
                fathers = [draw_genotype_dict(af_table, rng) for _ in range(K)]
                counts = alloc_offspring(N, shares)
                d = os.path.join(cell_dir, f"iter{it}")
                os.makedirs(d, exist_ok=True)
                offspring_rows = []
                for fi, dad in enumerate(fathers):
                    for _ in range(counts[fi]):
                        offspring_rows.append(mendelian_offspring_dict(dad, mother, rng))
                write_gerud3_input(os.path.join(d, "input.txt"), os.path.join(cell_dir, "freq.txt"),
                                    mother, offspring_rows, write_freq_file=not os.path.exists(os.path.join(cell_dir, "freq.txt")))
                manifest.append((fam, af_tag, it, d))
    return manifest


if __name__ == "__main__":
    FAMILIES_AF_DIR = "/path/to/paternity_analysis/GERUD/GERUD_input/4_loci"

    print("=== Analysis 1: main N x K grid ===")
    m1c = generate_main_grid_colony2()
    print(f"  COLONY2: {len(m1c)} .dat files (expected {len(TARGET_RSKEW)*108})")
    m1g = generate_main_grid_gerud3()
    print(f"  GERUD3 : {len(m1g)} input.txt files (expected {len(TARGET_RSKEW)*4*5*108})")

    print("=== Analysis 2: K=1 specificity condition ===")
    m2c = generate_k1_colony2()
    print(f"  COLONY2: {len(m2c)} pooled .dat files (expected 108)")
    m2g = generate_k1_gerud3()
    print(f"  GERUD3 : {len(m2g)} input.txt files (expected {4*108})")

    print("=== Analysis 3: family-informed sensitivity analysis ===")
    families_af = load_families_af(FAMILIES_AF_DIR)
    m3c, cells = generate_family_colony2(families_af)
    print(f"  COLONY2: {len(m3c)} pooled .dat files (expected 108), {len(cells)} mothers/replicate (5 families x 2 AF)")
    print("  GERUD3 : NOT GENERATED BY DEFAULT -- this part of the analysis was run by")
    print("           hand by Riccardo himself (see ISTRUZIONI_family_test.txt /")
    print("           gerud3_family_results.csv), only for families 58 and 66, 15 reps.")
    print("           Set RUN_GERUD3_FAMILY_RECONSTRUCTION=True to generate an optional,")
    print("           clearly-labeled reconstruction (NOT the original input files).")
    if RUN_GERUD3_FAMILY_RECONSTRUCTION:
        m3g = generate_family_gerud3_reconstruction(families_af)
        print(f"  GERUD3 (reconstruction): {len(m3g)} input.txt files generated under"
              f" analysis3_family/gerud3_RECONSTRUCTION_not_original/")
