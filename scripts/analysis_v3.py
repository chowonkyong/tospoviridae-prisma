#!/usr/bin/env python3
"""v3 additions: Korea 2001 records, RefSeq flag/sensitivity, tentative N audit,
Wilson CIs for mismatch proportions. Reads included CSV only; sequences were
not retained at retrieval, so no sequence identity is computed here."""
import csv, json, math, collections
from pathlib import Path
ROOT = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(ROOT/"data/tospoviridae_included_records.csv", encoding="utf-8")))
assert len(rows) == 9630

def wilson(k, n):
    z = 1.959964; p = k/n; d = 1+z*z/n; c = p+z*z/(2*n)
    m = z*math.sqrt(p*(1-p)/n + z*z/(4*n*n))
    return {"k": k, "n": n, "pct": round(100*p, 2),
            "ci_lo": round(100*(c-m)/d, 2), "ci_hi": round(100*(c+m)/d, 2)}

def is_refseq(r): return r["accession"].startswith("NC_")
ref = [r for r in rows if is_refseq(r)]
non = [r for r in rows if not is_refseq(r)]

# candidate GenBank counterpart: same harmonised species + segment + exact length
from collections import defaultdict
nonkeys = defaultdict(list)
for r in non: nonkeys[(r["species"], r["segment"], int(r["length"]))].append(r)
pair_rows = []
for r in ref:
    cand = nonkeys.get((r["species"], r["segment"], int(r["length"])), [])
    iso = [c for c in cand if r["isolate"] and c["isolate"]
           and r["isolate"].lower() == c["isolate"].lower()]
    pair_rows.append({
        "refseq_accession": r["accession"], "species": r["species"],
        "segment": r["segment"], "length": int(r["length"]),
        "isolate": r["isolate"], "complete_like": r["complete_like"],
        "sample_country": r["sample_country"], "submitter_country": r["submitter_country"],
        "candidate_counterparts_same_species_segment_length": ";".join(c["accession"] for c in cand),
        "candidate_n": len(cand),
        "exact_isolate_counterparts": ";".join(c["accession"] for c in iso),
    })

def stats(ds):
    both = [r for r in ds if r["sample_country"] and r["submitter_country"]]
    kr = [r for r in ds if r["sample_country"] == "South Korea"]
    return {
        "n": len(ds),
        "segment": dict(collections.Counter(r["segment"] for r in ds)),
        "complete_like": wilson(sum(r["complete_like"]=="True" for r in ds), len(ds)),
        "tswv": wilson(sum(r["is_tswv"]=="True" for r in ds), len(ds)),
        "mismatch": wilson(sum(r["sample_country"]!=r["submitter_country"] for r in both), len(both)),
        "sample_country_present": wilson(sum(bool(r["sample_country"]) for r in ds), len(ds)),
        "ictv_species_present": len({r["species"] for r in ds if r["species_status"]=="ICTV species"}),
        "tentative_n": sum(r["species_status"]!="ICTV species" for r in ds),
        "korea_n": len(kr),
        "korea_complete_like": wilson(sum(r["complete_like"]=="True" for r in kr), len(kr)) if kr else None,
    }

both_all = [r for r in rows if r["sample_country"] and r["submitter_country"]]
batch = [r for r in both_all if r["sample_country"]=="Spain" and r["submitter_country"]=="France"]
nobatch = [r for r in both_all if r not in batch]
mism = lambda ds: wilson(sum(r["sample_country"]!=r["submitter_country"] for r in ds), len(ds))

# Korea 2001
kr2001 = [r for r in rows if r["sample_country"]=="South Korea" and r["collection_year"] in ("2001", "2001.0")]
assert len(kr2001) == 8, len(kr2001)
kr2001 = sorted(kr2001, key=lambda r: r["accession"])

# tentative N audit (metadata only)
tent = [r for r in rows if r["species_status"] != "ICTV species"]
def has_n(r):
    toks = [x.strip() for x in (r["genes"]+";"+r["products"]).split(";")]
    p = (r["products"] or "").lower()
    return ("N" in toks) or ("nucleocapsid" in p) or ("coat protein" in p)
tent_rows = []
groups = {}
for r in tent: groups.setdefault(r["species"], []).append(r)
for name in sorted(groups, key=lambda x: (-len(groups[x]), x)):
    ds = groups[name]
    s_ds = [r for r in ds if r["segment"]=="S"]
    tent_rows.append({
        "tentative_name": name, "n": len(ds),
        "L": sum(r["segment"]=="L" for r in ds), "M": sum(r["segment"]=="M" for r in ds),
        "S": len(s_ds), "unassigned": sum(r["segment"]=="unassigned" for r in ds),
        "S_with_N_annotation": sum(has_n(r) for r in s_ds),
        "S_complete_like": sum(r["complete_like"]=="True" for r in s_ds),
        "S_lengths_nt": ";".join(r["length"] for r in s_ds),
        "accessions": ";".join(r["accession"] for r in ds),
        "N_protein_identity": "not computed: sequence bases not retained in metadata table",
    })

out = {
  "korea_2001": {
    "n": len(kr2001),
    "accessions": [r["accession"] for r in kr2001],
    "isolates": sorted({r["isolate"] for r in kr2001}),
    "host": sorted({r["host"] for r in kr2001}),
    "collection_dates": sorted({r["collection_date"] for r in kr2001}),
    "submission_dates": sorted({r["submission_date"] for r in kr2001}),
    "genes": sorted({r["genes"] for r in kr2001}),
    "lengths": sorted({int(r["length"]) for r in kr2001}),
  },
  "mismatch_ci": {
    "all": mism(both_all),
    "batch_spain_france_n": len(batch),
    "batch_share_of_mismatches": wilson(len(batch), sum(r["sample_country"]!=r["submitter_country"] for r in both_all)),
    "excluding_batch": mism(nobatch),
  },
  "refseq": {
    "n": len(ref), "share": wilson(len(ref), len(rows)),
    "species_groups": len({r["species"] for r in ref}),
    "segment": dict(collections.Counter(r["segment"] for r in ref)),
    "complete_like": wilson(sum(r["complete_like"]=="True" for r in ref), len(ref)),
    "sample_country_missing": sum(not r["sample_country"] for r in ref),
    "tentative_n": sum(r["species_status"]!="ICTV species" for r in ref),
    "korea_n": sum(r["sample_country"]=="South Korea" for r in ref),
    "with_candidate_counterpart": sum(p["candidate_n"]>0 for p in pair_rows),
    "with_exact_isolate_counterpart": sum(bool(p["exact_isolate_counterparts"]) for p in pair_rows),
    "pairs": pair_rows,
  },
  "sensitivity": {"all": stats(rows), "excluding_refseq": stats(non), "refseq_only": stats(ref)},
  "tentative_N_audit": {
    "n": len(tent), "names": len(groups),
    "segment": dict(collections.Counter(r["segment"] for r in tent)),
    "S_n": sum(r["segment"]=="S" for r in tent),
    "S_with_N_annotation": sum(has_n(r) and r["segment"]=="S" for r in tent),
    "names_without_S_record": sorted(n for n, ds in groups.items()
                                     if not any(r["segment"]=="S" for r in ds)),
    "complete_like_n": sum(r["complete_like"]=="True" for r in tent),
    "rows": tent_rows,
    "sequence_bases_retained": False,
  },
  "companion_audits_same_retrieval_date": {
    "note": "Verified from Bromoviridae v3 and Betaflexiviridae v3 manuscripts in workspace, retrieved 2026-12-25. Complete-like definitions are family specific.",
    "sample_country_present_pct": {"Tospoviridae": wilson(8873, 9630),
                                   "Bromoviridae": wilson(10152, 11152),
                                   "Betaflexiviridae": wilson(15078, 16302)},
    "korea_complete_like": {"Tospoviridae": wilson(206, 356),
                            "Bromoviridae": wilson(414, 667),
                            "Betaflexiviridae": wilson(81, 441)},
  },
}
(ROOT/"data/summary_v3.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")

# Supplementary v3: copy v2 workbook, add RefSeq flag columns + S9/S10, extend S1
import openpyxl
wb = openpyxl.load_workbook(ROOT/"Supplementary_Tables_Tospoviridae_PRISMA.xlsx")
cand_map = {p["refseq_accession"]: p for p in pair_rows}
for sheet in ("S2_included_records", "S7_korea_records"):
    ws = wb[sheet]
    headers = [c.value for c in ws[1]]
    acc_i = headers.index("accession") + 1
    ws.cell(row=1, column=len(headers)+1, value="refseq_flag")
    ws.cell(row=1, column=len(headers)+2, value="refseq_candidate_counterparts")
    ws.cell(row=1, column=len(headers)+3, value="refseq_exact_isolate_counterparts")
    for row in ws.iter_rows(min_row=2):
        acc = row[acc_i-1].value
        r = row[0].row
        ws.cell(row=r, column=len(headers)+1, value="RefSeq (NC_)" if str(acc).startswith("NC_") else "")
        p = cand_map.get(acc)
        if p:
            ws.cell(row=r, column=len(headers)+2, value=p["candidate_counterparts_same_species_segment_length"])
            ws.cell(row=r, column=len(headers)+3, value=p["exact_isolate_counterparts"])
ws1 = wb["S1_summary"]
extra = [
 ("v3_mismatch_all", f"1350/8871 = {out['mismatch_ci']['all']['pct']}% (Wilson 95% CI {out['mismatch_ci']['all']['ci_lo']} to {out['mismatch_ci']['all']['ci_hi']}%)"),
 ("v3_mismatch_excluding_spain_france_batch", f"582/8103 = {out['mismatch_ci']['excluding_batch']['pct']}% (Wilson 95% CI {out['mismatch_ci']['excluding_batch']['ci_lo']} to {out['mismatch_ci']['excluding_batch']['ci_hi']}%)"),
 ("v3_refseq_records", len(ref)),
 ("v3_refseq_with_candidate_counterpart", out["refseq"]["with_candidate_counterpart"]),
 ("v3_refseq_with_exact_isolate_counterpart", out["refseq"]["with_exact_isolate_counterpart"]),
 ("v3_mismatch_excluding_refseq", f"1324/8806 = {out['sensitivity']['excluding_refseq']['mismatch']['pct']}% (Wilson 95% CI {out['sensitivity']['excluding_refseq']['mismatch']['ci_lo']} to {out['sensitivity']['excluding_refseq']['mismatch']['ci_hi']}%)"),
 ("v3_korea_2001_collection_records", len(kr2001)),
 ("v3_tentative_S_with_N_annotation", f"{out['tentative_N_audit']['S_with_N_annotation']}/{out['tentative_N_audit']['S_n']}"),
 ("v3_tentative_N_identity", "not computed: sequence bases not retained"),
]
for k, v in extra: ws1.append([k, v])

ws9 = wb.create_sheet("S9_refseq_sensitivity")
ws9.append(list(pair_rows[0].keys()))
for p in pair_rows: ws9.append(list(p.values()))
ws9.append([]); ws9.append(["sensitivity", "n", "complete_like_k", "complete_like_pct",
                            "tswv_pct", "mismatch_k", "mismatch_n", "mismatch_pct",
                            "mismatch_ci_lo", "mismatch_ci_hi", "ictv_species_present",
                            "tentative_n", "korea_n", "korea_complete_like_pct"])
for label, st in out["sensitivity"].items():
    ws9.append([label, st["n"], st["complete_like"]["k"], st["complete_like"]["pct"],
                st["tswv"]["pct"], st["mismatch"]["k"], st["mismatch"]["n"],
                st["mismatch"]["pct"], st["mismatch"]["ci_lo"], st["mismatch"]["ci_hi"],
                st["ictv_species_present"], st["tentative_n"], st["korea_n"],
                st["korea_complete_like"]["pct"] if st["korea_complete_like"] else ""])

ws10 = wb.create_sheet("S10_tentative_N_audit")
ws10.append(list(tent_rows[0].keys()))
for t in tent_rows: ws10.append(list(t.values()))
wb.save(ROOT/"Supplementary_Tables_Tospoviridae_PRISMA_v3.xlsx")
print(json.dumps({k: out[k] for k in ("korea_2001", "mismatch_ci")}, indent=1))
print("refseq", len(ref), "candidate", out["refseq"]["with_candidate_counterpart"],
      "exact isolate", out["refseq"]["with_exact_isolate_counterpart"])
print("tentative S+N", out["tentative_N_audit"]["S_with_N_annotation"], "/", out["tentative_N_audit"]["S_n"])
print("supplementary v3 written")
