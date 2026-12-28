"""
Question: SAbDab2 (Deane group, Nucleic Acids Research 2026, doi 10.1093/nar/gkag1091)
groups 23,385 antibody instances into 7,101 distinct antibodies, so the same antibody is
often solved more than once. That gives something antibody structure benchmarks need and do
not usually quote: the crystal-to-crystal spread of CDR-H3 for the same antibody, which is
the floor below which no H3 predictor can be scored against a single reference structure.

Data: SAbDab2 and RCSB PDB, nothing simulated.
  summary table: https://sabdab.opig.stats.ox.ac.uk/api/download/all-summary
  database counts: https://sabdab.opig.stats.ox.ac.uk/api/stats/summary
  coordinates:   https://files.rcsb.org/download/<id>.cif

Method: take antibodies whose SAbDab2 identifier appears in two or more different PDB entries
with the same VH sequence and the same CDR-H3 sequence, both solved by X-ray at 2.8 angstrom
or better. Superpose on the VH framework CA atoms (VH minus CDR1, CDR2 and CDR3), then
measure CDR-H3 CA RMSD. Pairs are split by whether each structure has an antigen bound.

Leakage guard: the unit is one antibody. A given SAbDab2 identifier contributes a single pair,
its best resolved one, so a heavily deposited antibody cannot dominate the distribution.

Run: python3 script.py     (about twenty minutes cold, coordinates cached in ../../cache_cd)
"""
import csv, json, os, subprocess, warnings
from collections import defaultdict
import numpy as np

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "..", "..", "cache_cd")
OUT = os.path.join(HERE, "result.txt")
SUMMARY_URL = "https://sabdab.opig.stats.ox.ac.uk/api/download/all-summary"
STATS_URL = "https://sabdab.opig.stats.ox.ac.uk/api/stats/summary"
MAX_RESOLUTION = 2.8
MAX_PAIRS = 200
THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
    "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
    "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V", "MSE": "M"}


def fetch(url, timeout=300):
    for attempt in range(3):
        done = subprocess.run(["curl", "-sL", "--max-time", str(timeout), url],
                              capture_output=True)
        if done.returncode == 0 and done.stdout:
            return done.stdout
    raise RuntimeError("could not fetch " + url)


def cached(name, url):
    path = os.path.join(CACHE, name)
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        with open(path + ".part", "wb") as fh:
            fh.write(fetch(url))
        os.replace(path + ".part", path)
    return path


def summary_rows():
    path = cached("all_summary.csv", SUMMARY_URL)
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def pdb_id_of(row):
    return row["PDB"].replace("pdb_0000", "").lower()


def chain_sequence(pdb_id, chain_id):
    """(sequence, residue list) for one chain, in coordinate order."""
    from Bio.PDB import MMCIFParser
    path = os.path.join(CACHE, pdb_id + ".cif")
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        cached(pdb_id + ".cif", "https://files.rcsb.org/download/%s.cif" % pdb_id)
    model = next(MMCIFParser(QUIET=True).get_structure(pdb_id, path).get_models())
    if chain_id not in [c.id for c in model]:
        return None, None
    residues = [r for r in model[chain_id]
                if r.id[0] in (" ", "H_MSE") and r.get_resname() in THREE_TO_ONE and "CA" in r]
    return "".join(THREE_TO_ONE[r.get_resname()] for r in residues), residues


def locate(chain_seq, fragment):
    """Map each position of the Fv sequence to a residue index in the chain.

    The chain is what was observed, so residues can be missing. Mapping through an alignment
    rather than through an offset is what keeps a disordered loop from shifting everything
    after it.
    """
    mapping = {}
    if fragment in chain_seq:
        start = chain_seq.index(fragment)
        return {i: start + i for i in range(len(fragment))}
    from Bio import Align
    aligner = Align.PairwiseAligner(
        mode="local", open_gap_score=-11, extend_gap_score=-1,
        substitution_matrix=Align.substitution_matrices.load("BLOSUM62"))
    try:
        best = aligner.align(chain_seq, fragment)[0]
    except Exception:
        return None
    for (c0, c1), (f0, f1) in zip(best.aligned[0], best.aligned[1]):
        for offset in range(f1 - f0):
            if chain_seq[c0 + offset] == fragment[f0 + offset]:
                mapping[f0 + offset] = c0 + offset
    if len(mapping) < 0.8 * len(fragment):
        return None
    positions = sorted(mapping)
    indices = [mapping[k] for k in positions]
    if indices != sorted(indices) or indices[-1] - indices[0] > len(fragment) + 25:
        return None      # the chain holds more than one copy of this Fv
    return mapping


def h3_and_framework(row, residues, chain_seq):
    """CA atoms of CDR-H3 and of the VH framework, for one instance."""
    vh, cdr3 = row["VH"], row["CDR-H3"]
    mapping = locate(chain_seq, vh)
    if mapping is None or cdr3 not in vh:
        return None
    cdr_spans = []
    for name in ("CDR-H1", "CDR-H2", "CDR-H3"):
        piece = row[name]
        if piece and piece in vh:
            offset = vh.index(piece)
            cdr_spans.append((offset, offset + len(piece)))
    if len(cdr_spans) != 3:
        return None
    h3_start = vh.index(cdr3)
    frame, loop = {}, {}
    for position in range(len(vh)):
        index = mapping.get(position)
        if index is None or index >= len(residues):
            continue
        atom = residues[index]["CA"]
        if any(a <= position < b for a, b in cdr_spans):
            if h3_start <= position < h3_start + len(cdr3):
                loop[position] = atom
        else:
            frame[position] = atom
    if len(loop) != len(cdr3) or len(frame) < 60:
        return None
    ordered = [loop[k] for k in sorted(loop)]
    steps = [np.linalg.norm(ordered[i + 1].coord - ordered[i].coord) for i in range(len(ordered) - 1)]
    if steps and max(steps) > 4.5:
        return None      # the matched residues are not one continuous loop
    return frame, loop


def rmsd_pair(row_a, row_b):
    from Bio.PDB import Superimposer
    parts = []
    for row in (row_a, row_b):
        sequence, residues = chain_sequence(pdb_id_of(row), row["Hchain"])
        if not sequence:
            return None
        piece = h3_and_framework(row, residues, sequence)
        if piece is None:
            return None
        parts.append(piece)
    (frame_a, loop_a), (frame_b, loop_b) = parts
    shared_frame = sorted(set(frame_a) & set(frame_b))
    shared_loop = sorted(set(loop_a) & set(loop_b))
    if len(shared_frame) < 60 or len(shared_loop) < 4:
        return None
    sup = Superimposer()
    sup.set_atoms([frame_a[k] for k in shared_frame], [frame_b[k] for k in shared_frame])
    rotation, translation = sup.rotran
    fixed = np.array([loop_a[k].coord for k in shared_loop])
    other = np.array([loop_b[k].coord for k in shared_loop]) @ rotation + translation
    loop_rmsd = float(np.sqrt(((fixed - other) ** 2).sum(axis=1).mean()))
    return loop_rmsd, float(sup.rms)


def main():
    os.makedirs(CACHE, exist_ok=True)
    rows = summary_rows()
    stats = json.loads(fetch(STATS_URL))

    instances = len(rows)
    pdb_entries = len({r["PDB"] for r in rows})
    antibodies = len({r["SABDAB_ID"] for r in rows if r["SABDAB_ID"]})
    with_antigen = sum(1 for r in rows if r["antigen_chain"])

    groups = defaultdict(list)
    for row in rows:
        if (row["method"] != "XRAY" or not row["SABDAB_ID"] or not row["VH"]
                or not row["CDR-H3"] or not row["Hchain"]):
            continue
        try:
            resolution = float(row["resolution"])
        except (TypeError, ValueError):
            continue
        if resolution > MAX_RESOLUTION:
            continue
        row["_resolution"] = resolution
        groups[(row["SABDAB_ID"], row["VH"], row["CDR-H3"])].append(row)

    candidates = []
    for key, members in groups.items():
        by_entry = {}
        for row in sorted(members, key=lambda r: r["_resolution"]):
            by_entry.setdefault(row["PDB"], row)
        if len(by_entry) < 2:
            continue
        chosen = sorted(by_entry.values(), key=lambda r: r["_resolution"])[:2]
        candidates.append((key, chosen))
    candidates.sort(key=lambda item: max(r["_resolution"] for r in item[1]))

    results, dropped = [], []
    for key, (first, second) in candidates:
        if len(results) >= MAX_PAIRS:
            break
        try:
            measured = rmsd_pair(first, second)
        except Exception:
            continue
        if measured is None:
            continue
        loop_rmsd, frame_rmsd = measured
        if frame_rmsd > 1.5:
            dropped.append((key[0], frame_rmsd))
            continue
        bound = sum(1 for r in (first, second) if r["antigen_chain"])
        results.append({"sabdab_id": key[0], "h3": key[2], "h3_length": len(key[2]),
                        "pdb_a": pdb_id_of(first), "pdb_b": pdb_id_of(second),
                        "resolution": max(first["_resolution"], second["_resolution"]),
                        "bound": bound, "h3_rmsd": loop_rmsd, "framework_rmsd": frame_rmsd})
        print("%s %s/%s H3 len %d bound %d  H3 RMSD %.2f  framework %.2f"
              % (key[0], results[-1]["pdb_a"], results[-1]["pdb_b"], results[-1]["h3_length"],
                 bound, loop_rmsd, frame_rmsd), flush=True)

    h3 = np.array([r["h3_rmsd"] for r in results])
    frame = np.array([r["framework_rmsd"] for r in results])
    both_bound = np.array([r["h3_rmsd"] for r in results if r["bound"] == 2])
    mixed = np.array([r["h3_rmsd"] for r in results if r["bound"] == 1])
    both_free = np.array([r["h3_rmsd"] for r in results if r["bound"] == 0])
    long_h3 = np.array([r["h3_rmsd"] for r in results if r["h3_length"] >= 15])
    short_h3 = np.array([r["h3_rmsd"] for r in results if r["h3_length"] < 15])

    lines = []
    lines.append("HEADLINE: Across %d antibodies that SAbDab2 solves twice, with the same VH "
                 "and the same CDR-H3 in two different X-ray entries at %.1f angstrom or "
                 "better, the CDR-H3 backbone moves a median %.2f and mean %.2f angstrom "
                 "between the two crystals after framework superposition (framework itself "
                 "%.2f angstrom), %.0f%% of pairs exceed 1.0 angstrom and %.0f%% exceed 2.0, "
                 "so a single reference structure carries that much irreducible disagreement "
                 "before any predictor is scored against it." % (
                     len(results), MAX_RESOLUTION, float(np.median(h3)), float(h3.mean()),
                     float(np.median(frame)), 100.0 * float((h3 > 1.0).mean()),
                     100.0 * float((h3 > 2.0).mean())))
    lines.append("")
    lines.append("A. Reproducing the SAbDab2 counts from the summary table")
    lines.append("antibody instances: %d (database reports %d)" % (instances, stats["antibody_instances"]))
    lines.append("PDB entries: %d (database reports %d)" % (pdb_entries, stats["PDB_entries"]))
    lines.append("distinct antibodies: %d (database reports %d SAbDab2 entries)"
                 % (antibodies, stats["SAbDab2_entries"]))
    lines.append("instances with an antigen: %d (database reports %d)" % (with_antigen, stats["with_antigen"]))
    lines.append("instances per distinct antibody: %.2f" % (instances / antibodies))
    lines.append("")
    lines.append("B. Crystal to crystal spread of CDR-H3 for the same antibody")
    lines.append("antibodies with two or more X-ray entries at %.1f angstrom or better, same VH "
                 "and same CDR-H3: %d" % (MAX_RESOLUTION, len(candidates)))
    lines.append("pairs measured: %d" % len(results))
    lines.append("pairs dropped because the VH frameworks did not superpose within 1.5 angstrom "
                 "(mapping or assembly artefacts): %d" % len(dropped))
    lines.append("CDR-H3 CA RMSD: median %.2f, mean %.2f, sd %.2f, 90th percentile %.2f, max %.2f"
                 % (np.median(h3), h3.mean(), h3.std(ddof=1), np.percentile(h3, 90), h3.max()))
    lines.append("framework CA RMSD over the same pairs: median %.2f, mean %.2f"
                 % (np.median(frame), frame.mean()))
    lines.append("pairs above 1.0 angstrom: %d of %d (%.0f%%)"
                 % (int((h3 > 1.0).sum()), len(h3), 100.0 * (h3 > 1.0).mean()))
    lines.append("pairs above 2.0 angstrom: %d of %d (%.0f%%)"
                 % (int((h3 > 2.0).sum()), len(h3), 100.0 * (h3 > 2.0).mean()))
    lines.append("")
    lines.append("C. Where the movement sits")
    for name, values in (("both structures antigen bound", both_bound),
                         ("one bound one free", mixed),
                         ("both free", both_free),
                         ("CDR-H3 of 15 residues or more", long_h3),
                         ("CDR-H3 shorter than 15 residues", short_h3)):
        if len(values):
            lines.append("  %-34s n=%3d  median %.2f  mean %.2f"
                         % (name, len(values), np.median(values), values.mean()))
    if len(results) > 5:
        from scipy.stats import spearmanr
        rho = spearmanr([r["h3_length"] for r in results], [r["h3_rmsd"] for r in results])
        lines.append("CDR-H3 length against RMSD: Spearman rho %.2f, p %.4f"
                     % (rho.statistic, rho.pvalue))
    lines.append("")
    lines.append("antibody  entries  H3 length  worst resolution  H3 RMSD  framework RMSD")
    for r in sorted(results, key=lambda r: -r["h3_rmsd"])[:20]:
        lines.append("  %s %s/%s %3d %6.2f %8.2f %8.2f"
                     % (r["sabdab_id"], r["pdb_a"], r["pdb_b"], r["h3_length"],
                        r["resolution"], r["h3_rmsd"], r["framework_rmsd"]))
    text = "\n".join(lines) + "\n"
    open(OUT, "w").write(text)
    print(text)


if __name__ == "__main__":
    main()
