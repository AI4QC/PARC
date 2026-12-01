"""Assemble the PARC external blind-test set (structures, references, filters, overlap audit).

Inputs (passed as arguments, read as data only):
  refdata   clone of github.com/aoterodelaroza/refdata (BH9 + GMTKN55 barrier sets, din format)
  rdb7_zip  RDB7_xyz.zip used to build rRDB7 (training geometries)
  rdb7_csv  reaction-aware manifest (Mol, reaction, type, split)
  out       output package directory (created; must not exist)

Inclusion rule, fixed before any model inference: every species of a barrier entry contains
only H, C, N, O, has charge 0 and spin multiplicity 1 (the conditions PARC was trained on).
Conformational sets (BHROT27 rotation, INV24 inversion) are not reaction barriers and are left out.
"""
import collections, csv, hashlib, json, shutil, sys, zipfile
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import rdDetermineBonds

RDLogger.DisableLog("rdApp.*")
REFDATA, RDB7_ZIP, RDB7_CSV, OUT = map(Path, sys.argv[1:5])
REFDATA_COMMIT = sys.argv[5] if len(sys.argv) > 5 else None
ALLOWED = {"H", "C", "N", "O"}
SETS = {  # name: (din file, structure directory, file prefix, reference description)
    "BH9": ("10_din/bh9_bh.din", "20_bh9", "",
            "DLPNO-CCSD(T)/CBS; Prasad et al., J. Chem. Theory Comput. 2022, 18, 151-166"),
    "BHPERI": ("10_din-GMTKN55/bhperi.din", "30_collection-GMTKN55/bhperi", "",
               "W1-F12/W2-F12 and earlier high-level values as collected in GMTKN55"),
    "BHDIV10": ("10_din-GMTKN55/bhdiv10.din", "30_collection-GMTKN55/bhdiv10", "", "GMTKN55 reference"),
    "BH76": ("10_din-GMTKN55/bh76.din", "30_collection-GMTKN55/bh76", "", "GMTKN55 reference"),
    "PX13": ("10_din-GMTKN55/px13.din", "30_collection-GMTKN55/px13", "", "W2-F12 (Karton et al.) via GMTKN55"),
    "WCPT18": ("10_din-GMTKN55/wcpt18.din", "30_collection-GMTKN55/wcpt18", "", "W1-F12/W2-F12 (Karton et al.) via GMTKN55"),
}
LEFT_OUT = {"BHROT27": "rotational barriers (conformational, no bond rearrangement)",
            "INV24": "inversion/racemization barriers (conformational)"}


def parse_din(path):
    lines = [l.strip() for l in path.read_text().splitlines()]
    lines = [l for l in lines if l and not l.startswith("#")]
    entries, i = [], 0
    while i < len(lines):
        terms = []
        while lines[i] != "0":
            terms.append((float(lines[i]), lines[i + 1]))
            i += 2
        parts = lines[i + 1].split()
        entries.append(dict(terms=terms, value=float(parts[0]), label=parts[1] if len(parts) > 1 else ""))
        i += 2
    return entries


def read_xyz(path):
    text = path.read_text()
    rows = text.splitlines()
    n = int(rows[0].split()[0])
    charge, mult = (int(x) for x in rows[1].split()[:2])
    atoms = [r.split()[0] for r in rows[2:2 + n]]
    assert len(atoms) == n, path
    return dict(text=text, n=n, charge=charge, mult=mult, symbols=atoms)


def smiles(xyz_text):
    block = "\n".join(xyz_text.splitlines()[:1] + [""] + xyz_text.splitlines()[2:])
    m = Chem.MolFromXYZBlock(block)
    rdDetermineBonds.DetermineBonds(m, charge=0, embedChiral=False)
    return Chem.MolToSmiles(Chem.RemoveHs(m), isomericSmiles=False)


def formula(symbols):
    return tuple(sorted(collections.Counter(symbols).items()))


def main():
    if OUT.exists():
        raise SystemExit(f"{OUT} exists")
    structures, entries, excluded = {}, [], collections.Counter()
    for set_name, (din, sdir, _, refdesc) in SETS.items():
        for k, e in enumerate(parse_din(REFDATA / din)):
            pos = [(c, s) for c, s in e["terms"] if c > 0]
            neg = [(c, s) for c, s in e["terms"] if c < 0]
            assert len(pos) == 1 and pos[0][0] == 1.0, (set_name, e)
            species = {}
            for c, s in e["terms"]:
                if s not in structures:
                    structures[s] = dict(set=set_name, path=REFDATA / sdir / f"{s}.xyz", **read_xyz(REFDATA / sdir / f"{s}.xyz"))
                species[s] = structures[s]
            ts = pos[0][1]
            # mass balance: TS composition equals the weighted sum of the other side
            side = collections.Counter()
            for c, s in neg:
                for z in structures[s]["symbols"]:
                    side[z] += int(round(-c))
            balanced = side == collections.Counter(structures[ts]["symbols"])
            reasons = []
            elems = set(z for s in species.values() for z in s["symbols"])
            if not elems <= ALLOWED:
                reasons.append("elements " + "".join(sorted(elems - ALLOWED)))
            if any(s["charge"] != 0 for s in species.values()):
                reasons.append("charged species")
            if any(s["mult"] != 1 for s in species.values()):
                reasons.append("open-shell species")
            if not balanced:
                reasons.append("unbalanced entry")
            label = e["label"] or f"{set_name}_{k + 1}"
            direction = "reverse" if label.endswith("reverse") else ("forward" if label.endswith("forward") else "as listed")
            entries.append(dict(entry_id=f"{set_name}:{label}", set=set_name, label=label, direction=direction,
                                reaction_type=(ts.split("_")[1] if set_name == "BH9" else ""),
                                ts=ts, other_side=";".join(f"{int(round(-c))}x{s}" if round(-c) != 1 else s for c, s in neg),
                                reference_kcal_mol=e["value"], reference=refdesc,
                                included=not reasons, exclusion_reason="; ".join(reasons)))
            for r in reasons:
                excluded[(set_name, r)] += 1

    def side_names(entry):
        out = []
        for x in entry["other_side"].split(";"):
            n, _, nm = x.partition("x")
            if nm and n.isdigit():
                out += [nm] * int(n)
            else:
                out.append(x)
        return out

    used = {s for e in entries if e["included"] for s in [e["ts"]] + side_names(e)}
    ts_names = {e["ts"] for e in entries}

    # --- overlap audit against all RDB7 reactant/product structures (any split) ---
    rows = list(csv.DictReader(RDB7_CSV.open()))
    meta = {r["Mol"]: r for r in rows}
    need = {formula(structures[s]["symbols"]) for s in used if s not in ts_names}
    rdb7_smiles, failures = {}, 0
    with zipfile.ZipFile(RDB7_ZIP) as z:
        for name in z.namelist():
            mol = Path(name).stem
            if mol not in meta or meta[mol]["type"] == "TS":
                continue
            text = z.read(name).decode()
            sym = [l.split()[0] for l in text.splitlines()[2:] if l.strip()]
            if formula(sym) not in need:
                continue
            try:
                rdb7_smiles[mol] = smiles(text)
            except Exception:
                failures += 1
    by_smiles = collections.defaultdict(list)
    for mol, smi in rdb7_smiles.items():
        by_smiles[smi].append(mol)
    rxn = collections.defaultdict(lambda: {"R": [], "P": [], "split": ""})
    for mol, smi in rdb7_smiles.items():
        r = meta[mol]
        rxn[r["reaction"]][r["type"]].append(smi)
        rxn[r["reaction"]]["split"] = r["split"]
    n_species = collections.Counter(r["reaction"] for r in rows if r["type"] != "TS")
    complete = {k: v for k, v in rxn.items() if len(v["R"]) + len(v["P"]) == n_species[k]}
    rdb7_pairs = {}
    for k, v in complete.items():
        rdb7_pairs[(tuple(sorted(v["R"])), tuple(sorted(v["P"])))] = (k, v["split"])
    n_p = collections.Counter(r["reaction"] for r in rows if r["type"] == "P")
    p_side, r_side = collections.defaultdict(list), collections.defaultdict(list)
    for k, v in rxn.items():
        if len(v["P"]) == n_p[k]:
            p_side[tuple(sorted(v["P"]))].append(f"{k}({v['split']})")
        if len(v["R"]) == 1:
            r_side[tuple(v["R"])].append(f"{k}({v['split']})")

    species_smiles = {}
    for s in used:
        st = structures[s]
        if s in ts_names:
            continue
        try:
            species_smiles[s] = smiles(st["text"])
        except Exception:
            species_smiles[s] = None

    # BH9 reactant/product sets for reaction-level matching
    bh9_sides = collections.defaultdict(lambda: {"R": [], "P": []})
    for s in used:
        if structures[s]["set"] != "BH9":
            continue
        stem = s.split("_", 2)[2]          # e.g. 12R1, 12P, 12TS
        tail = stem.lstrip("0123456789")
        num = stem[: len(stem) - len(tail)]
        key = (s.split("_")[1], num)
        if tail.startswith("R"):
            bh9_sides[key]["R"].append(species_smiles.get(s))
        elif tail.startswith("P"):
            bh9_sides[key]["P"].append(species_smiles.get(s))

    for e in entries:
        if not e["included"]:
            e.update(molecule_overlap="", reaction_overlap="")
            continue
        hits = []
        for s in side_names(e):
            smi = species_smiles.get(s)
            if smi and smi in by_smiles:
                hits.append(f"{s}->{len(by_smiles[smi])} RDB7 R/P")
        e["molecule_overlap"] = "; ".join(hits)
        e["reaction_overlap"] = "not testable (products not in set)"
        if e["set"] != "BH9":
            side = [species_smiles.get(x) for x in side_names(e)]
            partner = [o for o in entries if o["ts"] == e["ts"] and o is not e and o["included"]]
            if None in side:
                e["reaction_overlap"] = "unresolved (bond perception failed)"
            elif partner:
                other = [species_smiles.get(x) for x in side_names(partner[0])]
                a, b = tuple(sorted(side)), tuple(sorted(other))
                m = None if None in other else (rdb7_pairs.get((a, b)) or rdb7_pairs.get((b, a)))
                e["reaction_overlap"] = f"MATCH {m[0]} ({m[1]})" if m else "none (both sides from paired entry)"
            elif len(side) >= 2:
                hits = p_side.get(tuple(sorted(side)), [])
                e["reaction_overlap"] = ("POSSIBLE: RDB7 reverse with same fragments " + ",".join(hits)) if hits else "none (no RDB7 reaction gives these fragments)"
            else:
                n = len({meta[m]["reaction"] for m in by_smiles.get(side[0], [])})
                e["reaction_overlap"] = (f"products unknown; reactant appears in {n} RDB7 reactions (any role)" if n
                                         else "none (reactant absent from RDB7)")
        if e["set"] == "BH9":
            stem = e["ts"].split("_", 2)[2]
            key = (e["ts"].split("_")[1], stem[: len(stem) - len(stem.lstrip("0123456789"))])
            side = bh9_sides[key]
            if None in side["R"] + side["P"]:
                e["reaction_overlap"] = "unresolved (bond perception failed)"
            else:
                a, b = tuple(sorted(side["R"])), tuple(sorted(side["P"]))
                m = rdb7_pairs.get((a, b)) or rdb7_pairs.get((b, a))
                e["reaction_overlap"] = f"MATCH {m[0]} ({m[1]})" if m else "none"

    # analysis subsets: primary = BH9 + BHPERI without any possible RDB7 reaction overlap;
    # supplementary = small-molecule GMTKN55 sets and flagged entries (reported separately)
    for e in entries:
        if not e["included"]:
            e["subset"] = ""
        elif e["set"] in ("BH9", "BHPERI") and not e["reaction_overlap"].startswith(("MATCH", "POSSIBLE")):
            e["subset"] = "primary"
        else:
            e["subset"] = "supplementary"

    # --- sizes and package ---
    def heavy(s):
        return sum(z != "H" for z in structures[s]["symbols"])

    for e in entries:
        e["ts_atoms"] = structures[e["ts"]]["n"]
        e["ts_heavy_atoms"] = heavy(e["ts"])
    xyzdir = OUT / "xyz"
    for s in sorted(used):
        st = structures[s]
        d = xyzdir / st["set"]
        d.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(st["path"], d / f"{s}.xyz")
    struct_rows = []
    for s in sorted(used, key=lambda s: (structures[s]["n"], s)):
        st = structures[s]
        role = "TS" if s in ts_names else "minimum"
        struct_rows.append(dict(structure=s, set=st["set"], file=f"xyz/{st['set']}/{s}.xyz", role=role,
                                n_atoms=st["n"], n_heavy_atoms=heavy(s), formula="".join(f"{a}{n}" for a, n in formula(st["symbols"])),
                                charge=st["charge"], multiplicity=st["mult"],
                                sha256=hashlib.sha256((xyzdir / st["set"] / f"{s}.xyz").read_bytes()).hexdigest()))
    with (OUT / "barriers.csv").open("w", newline="") as f:
        cols = ["entry_id", "set", "label", "direction", "reaction_type", "ts", "other_side", "reference_kcal_mol",
                "ts_atoms", "ts_heavy_atoms", "included", "subset", "exclusion_reason", "molecule_overlap", "reaction_overlap", "reference"]
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for e in entries:
            w.writerow({c: e[c] for c in cols})
    with (OUT / "structures.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(struct_rows[0]))
        w.writeheader()
        w.writerows(struct_rows)
    inc = [e for e in entries if e["included"]]
    summary = dict(
        refdata_commit=REFDATA_COMMIT, rdkit=Chem.rdBase.rdkitVersion,
        entries_by_subset=collections.Counter(e["subset"] for e in entries if e["included"]),
        entries_total=len(entries), entries_included=len(inc),
        included_by_set=collections.Counter(e["set"] for e in inc),
        excluded_reasons={f"{a}: {b}": n for (a, b), n in excluded.items()},
        left_out_sets=LEFT_OUT,
        structures_included=len(used),
        structure_atoms_range=[min(r["n_atoms"] for r in struct_rows), max(r["n_atoms"] for r in struct_rows)],
        ts_heavy_atom_bins={b: sum(1 for e in inc if lo <= e["ts_heavy_atoms"] <= hi) for b, (lo, hi) in
                            {"<=7": (0, 7), "8-12": (8, 12), "13-20": (13, 20), ">20": (21, 999)}.items()},
        structure_atom_bins={b: sum(1 for r in struct_rows if lo <= r["n_atoms"] <= hi) for b, (lo, hi) in
                             {"<=20": (0, 20), "21-40": (21, 40), "41-60": (41, 60), "61-80": (61, 80), ">80": (81, 9999)}.items()},
        rdb7_formula_matched_structures=len(rdb7_smiles), rdb7_bond_perception_failures=failures,
        reaction_overlap_matches=[e["entry_id"] + " " + e["reaction_overlap"] for e in inc if e["reaction_overlap"].startswith("MATCH")],
        entries_with_molecule_overlap=sum(1 for e in inc if e["molecule_overlap"]),
    )
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, default=dict) + "\n")
    print(json.dumps(summary, indent=1, default=dict))


if __name__ == "__main__":
    main()
