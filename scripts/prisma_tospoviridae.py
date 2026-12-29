#!/usr/bin/env python3
"""
PRISMA-style audit of family Tospoviridae records in NCBI Nucleotide.
Retrieval: 2026-12-25, query Tospoviridae[Organism] (nuccore).
Segment-aware: L/M/S are never summed into a single genome count.
Usage: python3 prisma_tospoviridae.py [--skip-download]
Outputs data/tospoviridae_raw_records.csv and data/retrieval_log.json
"""
import argparse, csv, json, re, sys, time
from pathlib import Path
import requests

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
OUT = Path(__file__).resolve().parent / "data"
QUERY = "Tospoviridae[Organism]"
RETRIEVAL_DATE = "2026-12-25"
TOOL = {"tool": "tospoviridae_prisma", "email": "chowonkyong@example.org"}

COUNTRIES = [
    "South Korea","North Korea","United States","United Kingdom","Czech Republic",
    "New Zealand","South Africa","Saudi Arabia","Costa Rica","Dominican Republic",
    "Sri Lanka","Burkina Faso","Sierra Leone","Papua New Guinea","Bosnia and Herzegovina",
    "China","Japan","India","Brazil","Mexico","Spain","Italy","France","Germany",
    "Netherlands","Australia","Canada","Argentina","Chile","Peru","Colombia","Ecuador",
    "Thailand","Vietnam","Indonesia","Malaysia","Philippines","Taiwan","Iran","Turkey",
    "Turkiye","Israel","Egypt","Kenya","Nigeria","Ethiopia","Uganda","Tanzania","Zambia",
    "Zimbabwe","Morocco","Tunisia","Algeria","Greece","Portugal","Poland","Hungary",
    "Romania","Bulgaria","Serbia","Croatia","Slovenia","Slovakia","Austria","Switzerland",
    "Belgium","Denmark","Sweden","Norway","Finland","Ireland","Russia","Ukraine","Belarus",
    "Lithuania","Latvia","Estonia","Georgia","Armenia","Azerbaijan","Kazakhstan","Uzbekistan",
    "Pakistan","Bangladesh","Nepal","Myanmar","Cambodia","Laos","Singapore","Paraguay",
    "Uruguay","Bolivia","Venezuela","Guatemala","Honduras","Panama","Cuba","Jamaica",
    "Haiti","Guadeloupe","Martinique","Reunion","Mauritius","Madagascar","Mozambique",
    "Angola","Cameroon","Ghana","Senegal","Mali","Sudan","Iraq","Jordan","Lebanon",
    "Syria","Yemen","Oman","Qatar","Kuwait","Cyprus","Malta","Iceland","Luxembourg",
    "Montenegro","Albania","Macedonia","Moldova","Mongolia","Bhutan","Afghanistan",
    "Fiji","Samoa","Tonga","Vanuatu","Guyana","Suriname","Belize","Nicaragua","El Salvador",
    "Puerto Rico","USA","UK","Korea",
    # Country names as deposited in other languages, plus one concatenated
    # form ("Republic Ofkorea", 8 Korean records). Without these, v1 left
    # 106 submitter countries falsely missing (Brasil 86, Italia 8,
    # Espana 4, Ofkorea 8). City-only affiliations stay missing.
    "Brasil","Italia","Espana","España","Ofkorea",
]
COUNTRY_ALIAS = {"USA": "United States", "UK": "United Kingdom", "Korea": "South Korea",
                 "Turkiye": "Turkey", "Viet Nam": "Vietnam", "Russian Federation": "Russia",
                 "Iran (Islamic Republic of)": "Iran", "Czechia": "Czech Republic",
                 "Brasil": "Brazil", "Italia": "Italy", "Espana": "Spain",
                 "España": "Spain", "Ofkorea": "South Korea"}

def norm_country(c):
    if not c:
        return ""
    c = c.strip().strip(".")
    return COUNTRY_ALIAS.get(c, c)

def parse_submitter_country(affiliation):
    """Country = last recognised country name in the Direct Submission affiliation.
    No fallback to sample country: missing stays missing."""
    if not affiliation:
        return ""
    text = affiliation.strip().rstrip(".")
    # affiliation usually ends with country; check tail first
    tail = text.split(",")[-1].strip()
    for c in COUNTRIES:
        if tail.lower() == c.lower() or tail.lower().endswith(" " + c.lower()):
            return norm_country(c)
    # otherwise last occurrence in text
    best, bestpos = "", -1
    for c in COUNTRIES:
        for m in re.finditer(r"\b" + re.escape(c) + r"\b", text, re.I):
            if m.start() > bestpos:
                best, bestpos = c, m.start()
    return norm_country(best)

def unwrap(block):
    """Join GenBank continuation lines (12-space indent)."""
    lines = block.split("\n")
    out = []
    for ln in lines:
        if ln.startswith("            ") and out:
            out[-1] += " " + ln.strip()
        else:
            out.append(ln.rstrip())
    return out

def parse_record(rec):
    head = rec.split("\nORIGIN")[0]
    # drop translations to keep qualifier parsing clean
    head = re.sub(r'/translation="[^"]*"', '/translation=""', head, flags=re.S)
    lines = unwrap(head)
    d = {}
    locus = next((l for l in lines if l.startswith("LOCUS")), "")
    m = re.search(r"LOCUS\s+(\S+)\s+(\d+)\s+bp\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)", locus)
    if m:
        d["locus"], d["length"], d["mol_type_locus"] = m.group(1), int(m.group(2)), m.group(3)
        d["division"], d["locus_date"] = m.group(5), m.group(6)
    else:
        d["locus"], d["length"] = "", 0
    def field(prefix):
        for l in lines:
            if l.startswith(prefix):
                return l[len(prefix):].strip()
        return ""
    d["definition"] = field("DEFINITION")
    d["accession"] = field("ACCESSION").split()[0] if field("ACCESSION") else ""
    d["version"] = field("VERSION").split()[0] if field("VERSION") else d["accession"]
    d["source"] = field("SOURCE")
    org_line = ""
    lineage = ""
    for i, l in enumerate(lines):
        if l.startswith("  ORGANISM"):
            org_line = l.replace("ORGANISM", "", 1).strip()
            # lineage is the following unwrapped continuation already merged? No:
            # lineage lines start with 12 spaces and were merged into ORGANISM line.
            lineage = org_line
            break
    d["organism_line"] = org_line
    d["lineage"] = lineage
    # references: direct submission affiliation + date
    d["submitter_affiliation"] = ""
    d["submission_date"] = ""
    for l in lines:
        if l.startswith("  JOURNAL"):
            j = l[len("  JOURNAL"):].strip()
            m2 = re.match(r"Submitted \(([^)]+)\)\s*(.*)", j)
            if m2:
                d["submission_date"] = m2.group(1)
                d["submitter_affiliation"] = m2.group(2).strip()
    d["submitter_country"] = parse_submitter_country(d["submitter_affiliation"])
    # source feature qualifiers
    quals = {}
    in_source = False
    for raw in head.split("\n"):
        if re.match(r"^     source\s", raw):
            in_source = True
            continue
        if in_source and re.match(r"^     \S", raw):
            break
        if in_source:
            qm = re.match(r'\s+/([^=]+)="(.*)"?\s*$', raw)
            if qm:
                key, val = qm.group(1).strip(), qm.group(2).strip().strip('"')
                quals.setdefault(key, val)
            elif re.match(r"\s+/\w+\s*$", raw):
                # flag qualifier such as /proviral or /environmental_sample:
                # record separately, never append to the previous value
                quals.setdefault("_flags", "")
                quals["_flags"] = (quals["_flags"] + ";" + raw.strip().lstrip("/")).strip(";")
            else:
                # continuation of previous qualifier value
                if quals:
                    k = [x for x in quals if x != "_flags"][-1]
                    quals[k] = (quals[k] + " " + raw.strip().strip('"')).strip()
    d["organism"] = quals.get("organism", "")
    d["host"] = quals.get("host", "")
    d["segment_qualifier"] = quals.get("segment", "")
    d["geo_loc_name"] = quals.get("geo_loc_name", quals.get("country", ""))
    d["collection_date"] = quals.get("collection_date", "")
    d["isolate"] = quals.get("isolate", quals.get("strain", ""))
    d["mol_type"] = quals.get("mol_type", "")
    d["taxon_id"] = quals.get("db_xref", "").replace("taxon:", "")
    d["note"] = quals.get("note", "")
    d["source_flags"] = quals.get("_flags", "")
    # gene / product markers across all features
    genes = sorted(set(re.findall(r'/gene="([^"]+)"', head)))
    products = sorted(set(re.findall(r'/product="([^"]+)"', head)))
    d["genes"] = ";".join(genes)
    d["products"] = ";".join(products)
    # sample country
    geo = d["geo_loc_name"]
    d["sample_country_raw"] = geo.split(":")[0].strip() if geo else ""
    d["sample_country"] = norm_country(d["sample_country_raw"])
    # years
    cy = re.search(r"(19|20)\d{2}", d["collection_date"])
    d["collection_year"] = int(cy.group(0)) if cy else ""
    sy = re.search(r"(19|20)\d{2}", d["submission_date"])
    d["submission_year"] = int(sy.group(0)) if sy else ""
    ly = re.search(r"(19|20)\d{2}", d.get("locus_date", ""))
    d["locus_year"] = int(ly.group(0)) if ly else ""
    return d

def download():
    OUT.mkdir(parents=True, exist_ok=True)
    s = requests.Session()
    r = s.get(BASE + "esearch.fcgi", params={**TOOL, "db": "nuccore", "term": QUERY,
              "retmode": "json", "retmax": 0, "usehistory": "y"}, timeout=60)
    r.raise_for_status()
    es = r.json()["esearchresult"]
    count, webenv, qkey = int(es["count"]), es["webenv"], es["querykey"]
    print(f"esearch count={count}")
    records, batch = [], 200
    for start in range(0, count, batch):
        for attempt in range(4):
            try:
                r = s.get(BASE + "efetch.fcgi",
                          params={**TOOL, "db": "nuccore", "query_key": qkey, "WebEnv": webenv,
                                  "retstart": start, "retmax": batch,
                                  "rettype": "gb", "retmode": "text"}, timeout=180)
                r.raise_for_status()
                break
            except Exception as e:
                print(f"  retry {start} attempt {attempt}: {e}", file=sys.stderr)
                time.sleep(3 * (attempt + 1))
        else:
            raise RuntimeError(f"efetch failed at {start}")
        chunks = [c for c in r.text.split("\n//") if c.strip().startswith("LOCUS")]
        records.extend(parse_record(c) for c in chunks)
        print(f"  {start + len(chunks)}/{count} parsed cumulative={len(records)}")
        time.sleep(0.4)
    log = {"retrieval_date": RETRIEVAL_DATE, "database": "NCBI Nucleotide (nuccore)",
           "query": QUERY, "esearch_count": count, "records_parsed": len(records),
           "method": "E-utilities esearch (usehistory) + efetch GenBank flatfile, batches of 200"}
    (OUT / "retrieval_log.json").write_text(json.dumps(log, indent=2), encoding="utf-8")
    return records, log

FIELDS = ["accession","version","locus","length","definition","organism","source",
          "lineage","taxon_id","host","segment_qualifier","geo_loc_name",
          "sample_country_raw","sample_country","collection_date","collection_year",
          "isolate","mol_type","genes","products","submitter_affiliation",
          "submitter_country","submission_date","submission_year","locus_date",
          "locus_year","division","note","source_flags"]


# ---------------------------------------------------------------------------
# Analysis (reads data/tospoviridae_raw_records.csv written by download())
# ---------------------------------------------------------------------------
import collections

# ICTV Tospoviridae chapter (posted September 2026): one genus,
# Orthotospovirus, 36 species. Mapping below uses that species/virus-name
# table plus three documented synonyms (peanut bud necrosis virus =
# groundnut bud necrosis virus; tomato yellow fruit ring virus = tomato
# yellow ring virus; soybean vein necrosis-associated virus = soybean vein
# necrosis virus; Hippeastrum chlorotic spot virus deposits sit in
# Orthotospovirus hippeflavi). Names not in the ICTV table are NOT merged:
# they stay as deposited and are flagged tentative/unclassified.
SPECIES_MAP = {
    "orthotospovirus tomatomaculae": ("Orthotospovirus tomatomaculae", "tomato spotted wilt virus"),
    "tomato spotted wilt virus": ("Orthotospovirus tomatomaculae", "tomato spotted wilt virus"),
    "tomato spotted wilt virus (hawaiian isolate)": ("Orthotospovirus tomatomaculae", "tomato spotted wilt virus"),
    "orthotospovirus arachinecrosis": ("Orthotospovirus arachinecrosis", "groundnut bud necrosis virus"),
    "groundnut bud necrosis virus": ("Orthotospovirus arachinecrosis", "groundnut bud necrosis virus"),
    "peanut bud necrosis virus": ("Orthotospovirus arachinecrosis", "groundnut bud necrosis virus"),
    "orthotospovirus arachianuli": ("Orthotospovirus arachianuli", "groundnut ringspot virus"),
    "groundnut ringspot virus": ("Orthotospovirus arachianuli", "groundnut ringspot virus"),
    "orthotospovirus arachiflavamaculae": ("Orthotospovirus arachiflavamaculae", "groundnut yellow spot virus"),
    "groundnut yellow spot virus": ("Orthotospovirus arachiflavamaculae", "groundnut yellow spot virus"),
    "peanut yellow spot virus": ("Orthotospovirus arachiflavamaculae", "groundnut yellow spot virus"),
    "orthotospovirus arachiflavi": ("Orthotospovirus arachiflavi", "groundnut chlorotic fan-spot virus"),
    "groundnut chlorotic fan-spot virus": ("Orthotospovirus arachiflavi", "groundnut chlorotic fan-spot virus"),
    "orthotospovirus impatiensnecromaculae": ("Orthotospovirus impatiensnecromaculae", "Impatiens necrotic spot virus"),
    "impatiens necrotic spot virus": ("Orthotospovirus impatiensnecromaculae", "Impatiens necrotic spot virus"),
    "orthotospovirus iridimaculaflavi": ("Orthotospovirus iridimaculaflavi", "iris yellow spot virus"),
    "iris yellow spot virus": ("Orthotospovirus iridimaculaflavi", "iris yellow spot virus"),
    "orthotospovirus capsiciflavi": ("Orthotospovirus capsiciflavi", "Capsicum chlorosis virus"),
    "capsicum chlorosis virus": ("Orthotospovirus capsiciflavi", "Capsicum chlorosis virus"),
    "orthotospovirus capsicimaculaflavi": ("Orthotospovirus capsicimaculaflavi", "pepper chlorotic spot virus"),
    "pepper chlorotic spot virus": ("Orthotospovirus capsicimaculaflavi", "pepper chlorotic spot virus"),
    "orthotospovirus capsiciflavianuli": ("Orthotospovirus capsiciflavianuli", "chilli yellow ringspot virus"),
    "chilli yellow ringspot virus": ("Orthotospovirus capsiciflavianuli", "chilli yellow ringspot virus"),
    "orthotospovirus tomatoflavi": ("Orthotospovirus tomatoflavi", "tomato chlorotic spot virus"),
    "tomato chlorotic spot virus": ("Orthotospovirus tomatoflavi", "tomato chlorotic spot virus"),
    "orthotospovirus tomatozonae": ("Orthotospovirus tomatozonae", "tomato zonate spot virus"),
    "tomato zonate spot virus": ("Orthotospovirus tomatozonae", "tomato zonate spot virus"),
    "orthotospovirus tomatanuli": ("Orthotospovirus tomatanuli", "tomato yellow ring virus"),
    "tomato yellow ring virus": ("Orthotospovirus tomatanuli", "tomato yellow ring virus"),
    "tomato yellow fruit ring virus": ("Orthotospovirus tomatanuli", "tomato yellow ring virus"),
    "orthotospovirus tomatonecroanuli": ("Orthotospovirus tomatonecroanuli", "tomato necrotic ringspot virus"),
    "tomato necrotic ringspot virus": ("Orthotospovirus tomatonecroanuli", "tomato necrotic ringspot virus"),
    "orthotospovirus tomatonecromaculae": ("Orthotospovirus tomatonecromaculae", "tomato necrotic spot-associated virus"),
    "tomato necrotic spot associated virus": ("Orthotospovirus tomatonecromaculae", "tomato necrotic spot-associated virus"),
    "tomato necrotic spot-associated virus": ("Orthotospovirus tomatonecromaculae", "tomato necrotic spot-associated virus"),
    "orthotospovirus glycininecrovenae": ("Orthotospovirus glycininecrovenae", "soybean vein necrosis virus"),
    "soybean vein necrosis virus": ("Orthotospovirus glycininecrovenae", "soybean vein necrosis virus"),
    "soybean vein necrosis-associated virus": ("Orthotospovirus glycininecrovenae", "soybean vein necrosis virus"),
    "orthotospovirus citrullomaculosi": ("Orthotospovirus citrullomaculosi", "watermelon silver mottle virus"),
    "watermelon silver mottle virus": ("Orthotospovirus citrullomaculosi", "watermelon silver mottle virus"),
    "orthotospovirus citrullonecrosis": ("Orthotospovirus citrullonecrosis", "watermelon bud necrosis virus"),
    "watermelon bud necrosis virus": ("Orthotospovirus citrullonecrosis", "watermelon bud necrosis virus"),
    "orthotospovirus cucurbichlorosis": ("Orthotospovirus cucurbichlorosis", "zucchini lethal chlorosis virus"),
    "zucchini lethal chlorosis virus": ("Orthotospovirus cucurbichlorosis", "zucchini lethal chlorosis virus"),
    "orthotospovirus meloflavi": ("Orthotospovirus meloflavi", "melon yellow spot virus"),
    "melon yellow spot virus": ("Orthotospovirus meloflavi", "melon yellow spot virus"),
    "orthotospovirus melotessellati": ("Orthotospovirus melotessellati", "melon severe mosaic virus"),
    "melon severe mosaic virus": ("Orthotospovirus melotessellati", "melon severe mosaic virus"),
    "orthotospovirus chrysanthinecrocaulis": ("Orthotospovirus chrysanthinecrocaulis", "chrysanthemum stem necrosis virus"),
    "chrysanthemum stem necrosis virus": ("Orthotospovirus chrysanthinecrocaulis", "chrysanthemum stem necrosis virus"),
    "orthotospovirus callaflavi": ("Orthotospovirus callaflavi", "calla lily chlorotic spot virus"),
    "calla lily chlorotic spot virus": ("Orthotospovirus callaflavi", "calla lily chlorotic spot virus"),
    "orthotospovirus hippeflavi": ("Orthotospovirus hippeflavi", "Hippeastrum chlorotic ringspot virus"),
    "hippeastrum chlorotic spot virus": ("Orthotospovirus hippeflavi", "Hippeastrum chlorotic ringspot virus"),
    "hippeastrum chlorotic ringspot virus": ("Orthotospovirus hippeflavi", "Hippeastrum chlorotic ringspot virus"),
    "orthotospovirus alstroemeriflavi": ("Orthotospovirus alstroemeriflavi", "Alstroemeria yellow spot virus"),
    "alstroemeria yellow spot virus": ("Orthotospovirus alstroemeriflavi", "Alstroemeria yellow spot virus"),
    "orthotospovirus alstroemerinecrosis": ("Orthotospovirus alstroemerinecrosis", "Alstroemeria necrotic streak virus"),
    "alstroemeria necrotic streak virus": ("Orthotospovirus alstroemerinecrosis", "Alstroemeria necrotic streak virus"),
    "orthotospovirus polygonianuli": ("Orthotospovirus polygonianuli", "Polygonum ringspot virus"),
    "polygonum ringspot virus": ("Orthotospovirus polygonianuli", "Polygonum ringspot virus"),
    "orthotospovirus phaseolinecrotessellati": ("Orthotospovirus phaseolinecrotessellati", "bean necrotic mosaic virus"),
    "bean necrotic mosaic virus": ("Orthotospovirus phaseolinecrotessellati", "bean necrotic mosaic virus"),
    "orthotospovirus eustomae": ("Orthotospovirus eustomae", "lisianthus necrotic ringspot virus"),
    "lisianthus necrotic ringspot virus": ("Orthotospovirus eustomae", "lisianthus necrotic ringspot virus"),
    "orthotospovirus fatsiae": ("Orthotospovirus fatsiae", "Fatsia japonica ringspot-associated virus"),
    "fatsia japonica ringspot-associated virus": ("Orthotospovirus fatsiae", "Fatsia japonica ringspot-associated virus"),
    "orthotospovirus morivenae": ("Orthotospovirus morivenae", "mulberry vein banding-associated virus"),
    "mulberry vein banding-associated virus": ("Orthotospovirus morivenae", "mulberry vein banding-associated virus"),
    "orthotospovirus limonii": ("Orthotospovirus limonii", "Limonium orthotospovirus 1"),
    "limonium orthotospovirus 1": ("Orthotospovirus limonii", "Limonium orthotospovirus 1"),
    "orthotospovirus barlerichlorosis": ("Orthotospovirus barlerichlorosis", "Barleria chlorosis-associated virus"),
    "barleria chlorosis-associated virus": ("Orthotospovirus barlerichlorosis", "Barleria chlorosis-associated virus"),
    "orthotospovirus scadoxiflavianuli": ("Orthotospovirus scadoxiflavianuli", "Scadoxus chlorotic ringspot virus"),
    "scadoxus chlorotic ringspot virus": ("Orthotospovirus scadoxiflavianuli", "Scadoxus chlorotic ringspot virus"),
    "orthotospovirus mercurialis": ("Orthotospovirus mercurialis", "Mercurialis orthotospovirus 1"),
    "mercurialis orthotospovirus 1": ("Orthotospovirus mercurialis", "Mercurialis orthotospovirus 1"),
    "orthotospovirus macadamianuli": ("Orthotospovirus macadamianuli", "Macadamia ringspot-associated virus"),
    "macadamia ringspot-associated virus": ("Orthotospovirus macadamianuli", "Macadamia ringspot-associated virus"),
}

THRIPS_GENERA = ["frankliniella", "thrips", "scirtothrips", "taeniothrips",
                 "neohydatothrips", "microcephalothrips", "ceratothripoides",
                 "dictyothrips", "dycothrips"]
HOST_COMMON = {
    "tomato": "Solanum", "cherry tomato": "Solanum", "pepper": "Capsicum",
    "hot pepper": "Capsicum", "red pepper": "Capsicum", "sweet pepper": "Capsicum",
    "bell pepper": "Capsicum", "chilli pepper": "Capsicum", "chili pepper": "Capsicum",
    "peanut": "Arachis", "groundnut": "Arachis", "tobacco": "Nicotiana",
    "lettuce": "Lactuca", "soybean": "Glycine", "soya": "Glycine",
    "watermelon": "Citrullus", "onion": "Allium", "cucumber": "Cucumis",
    "melon": "Cucumis", "cowpea": "Vigna", "potato": "Solanum",
    "chrysanthemum": "Chrysanthemum", "gerbera": "Gerbera",
    "eggplant": "Solanum", "aubergine": "Solanum", "zucchini": "Cucurbita",
    "pumpkin": "Cucurbita", "squash": "Cucurbita", "bean": "Phaseolus",
    "common bean": "Phaseolus", "pea": "Pisum", "cabbage": "Brassica",
    "cauliflower": "Brassica", "broccoli": "Brassica", "celery": "Apium",
    "carrot": "Daucus", "spinach": "Spinacia", "basil": "Ocimum",
    "petunia": "Petunia", "impatiens": "Impatiens", "lisianthus": "Eustoma",
    "calla lily": "Zantedeschia", "iris": "Iris", "dahlia": "Dahlia",
    "gladiolus": "Gladiolus", "tulip": "Tulipa", "lily": "Lilium",
    "orchid": "Orchidaceae", "rose": "Rosa", "strawberry": "Fragaria",
    "grape": "Vitis", "kiwifruit": "Actinidia", "papaya": "Carica",
    "banana": "Musa", "pineapple": "Ananas", "maize": "Zea", "corn": "Zea",
    "rice": "Oryza", "wheat": "Triticum", "barley": "Hordeum",
    "sunflower": "Helianthus", "cotton": "Gossypium", "sesame": "Sesamum",
    "perilla": "Perilla", "burdock": "Arctium", "ginger": "Zingiber",
    "garlic": "Allium", "leek": "Allium", "shallot": "Allium",
    "okra": "Abelmoschus", "bitter gourd": "Momordica", "gourd": "Cucurbitaceae",
    "sweet potato": "Ipomoea", "taro": "Colocasia", "yam": "Dioscorea",
}

# Operational complete-like length bands (nt), set from the observed
# length clusters of segment-annotated records and ICTV typical sizes
# (S about 2.9 kb, M about 4.8 kb, L about 8.9 kb; S is longer in the
# watermelon silver mottle virus clade). Length based only: a record in
# band is "complete-like", not proven complete at both termini.
COMPLETE_BANDS = {"L": (7800, 9500), "M": (4200, 5200), "S": (2400, 4000)}

def clean_organism(org):
    """Strip flag qualifiers merged by older parser runs; return (name, flags)."""
    flags = ""
    m = re.search(r"\s+/(proviral|environmental_sample)\s*$", org or "")
    if m:
        flags = m.group(1)
        org = org[:m.start()].strip()
    return (org or "").strip(), flags

def segment_from_qualifier(q):
    q = (q or "").split(" /")[0].strip().upper()
    q = q.replace("DEFECTIVE", "").strip()
    q = re.sub(r"[^A-Z0-9]", "", q)
    q = q.replace("RNA", "")
    if q in ("L", "1"):
        return "L"
    if q in ("M", "2"):
        return "M"
    if q in ("S", "3"):
        return "S"
    return ""

def segment_from_title(title):
    t = title or ""
    pats = [
        (r"\bsegment\s+RNA\s*([123])\b", {"1": "L", "2": "M", "3": "S"}),
        (r"\bsegment\s+(?:defective\s+)?([LMS])\b", None),
        (r"\b([LMS])\s+RNA\b", None),
        (r"\bRNA\s*[- ]?\s*([LMS])\b", None),
        (r"\bRNA\s*([123])\b", {"1": "L", "2": "M", "3": "S"}),
        (r"\b(large|medium|small)\s+(?:RNA|segment)\b",
         {"large": "L", "medium": "M", "small": "S"}),
    ]
    found = set()
    for pat, mp in pats:
        for m in re.finditer(pat, t, re.I):
            v = m.group(1)
            found.add(mp[v.lower()] if mp and v.lower() in mp else
                      mp[v] if mp else v.upper())
    return found.pop() if len(found) == 1 else ("CONFLICT" if found else "")

def segment_from_genes(genes, products, title):
    g = {x.strip().lower() for x in (genes or "").split(";") if x.strip()}
    p = (products or "").lower()
    t = (title or "").lower()
    segs = set()
    if g & {"rdrp", "l"} or "rna-dependent rna polymerase" in p or \
       "rna dependent rna polymerase" in p or re.search(r"\bl protein\b", p):
        segs.add("L")
    if g & {"nsm", "gngc", "gn/gc", "gn-gc", "gp", "gpp", "g", "g1-g2", "g1/g2", "mp"} \
       or "glycoprotein" in p or "movement protein" in p:
        segs.add("M")
    if g & {"n", "np", "nss", "nc"} or "nucleocapsid" in p or \
       "silencing suppressor" in p:
        segs.add("S")
    # title gene phrases when no feature annotation exists
    if not segs:
        if re.search(r"rna[- ]dependent rna polymerase|\brdrp\b|\bl protein\b", t):
            segs.add("L")
        if re.search(r"\bnsm\b|glycoprotein|movement protein", t):
            segs.add("M")
        if re.search(r"nucleocapsid|\bnss\b|silencing suppressor", t):
            segs.add("S")
    return segs.pop() if len(segs) == 1 else ("CONFLICT" if segs else "")

def host_class_and_genus(host):
    h = (host or "").strip()
    if not h:
        return "missing", ""
    low = h.lower()
    first = re.split(r"[\s;,(]+", low)[0]
    if first in THRIPS_GENERA or "thrips" in low:
        genus = first.capitalize() if first in THRIPS_GENERA else "Thrips (unspecified)"
        return "thrips vector", genus
    if low in HOST_COMMON:
        return "plant", HOST_COMMON[low]
    for common, genus in HOST_COMMON.items():
        if low.startswith(common + " ") or low.startswith(common + "("):
            return "plant", genus
    m = re.match(r"^([A-Z][a-z]+)\b", h)
    if m:
        return "plant", m.group(1)
    return "plant (common name only)", h.split("(")[0].strip()

def analyze():
    import pandas as pd
    root = Path(__file__).resolve().parent
    df = pd.read_csv(root / "data" / "tospoviridae_raw_records.csv",
                     dtype=str, keep_default_na=False)
    df["length"] = df["length"].astype(int)
    retrieved = len(df)
    # Re-parse submitter country from the affiliation text so that
    # --analyze reproduces parser fixes from the raw CSV alone (the raw
    # CSV submitter_country column was written at download time).
    df["submitter_country"] = df["submitter_affiliation"].apply(
        parse_submitter_country)

    cleaned = df["organism"].apply(clean_organism)
    df["organism_deposited"] = [c[0] for c in cleaned]
    df["proviral_flag"] = ["proviral" in c[1] for c in cleaned]
    if "source_flags" in df.columns:
        df["proviral_flag"] |= df["source_flags"].str.contains("proviral")
    df["environmental_flag"] = df["segment_qualifier"].str.contains("environmental_sample")
    if "source_flags" in df.columns:
        df["environmental_flag"] |= df["source_flags"].str.contains("environmental_sample")

    # ---- PRISMA sequential filters -------------------------------------
    reasons = pd.Series("", index=df.index)
    seen = set()
    for i, v in df["version"].items():
        if v in seen:
            reasons[i] = "duplicate accession.version"
        seen.add(v)
    reasons[(reasons == "") & (df["length"] < 200)] = "length < 200 nt"
    patent = (df["division"] == "PAT") | df["definition"].str.contains(
        r"patent", case=False)
    synth = df["definition"].str.contains(
        r"synthetic|cloning vector|expression vector|artificial construct",
        case=False) | df["organism_deposited"].str.contains(
        r"synthetic construct", case=False)
    reasons[(reasons == "") & patent] = "patent record"
    reasons[(reasons == "") & synth] = "synthetic/vector construct"
    non_tospo = ~df["lineage"].str.contains("Tospoviridae")
    reasons[(reasons == "") & non_tospo] = "lineage outside Tospoviridae"
    df["exclusion_reason"] = reasons
    inc = df[reasons == ""].copy()
    exc = df[reasons != ""].copy()
    flow = {"retrieved": retrieved,
            "duplicate": int((reasons == "duplicate accession.version").sum()),
            "length_lt_200": int((reasons == "length < 200 nt").sum()),
            "patent": int((reasons == "patent record").sum()),
            "synthetic_vector": int((reasons == "synthetic/vector construct").sum()),
            "non_tospoviridae": int((reasons == "lineage outside Tospoviridae").sum()),
            "included": len(inc)}
    assert flow["retrieved"] - sum(v for k, v in flow.items()
                                   if k not in ("retrieved", "included")) == flow["included"]

    # ---- species harmonisation ------------------------------------------
    def harmonise(org):
        hit = SPECIES_MAP.get(org.lower())
        if hit:
            return hit[0], hit[1], "ICTV species"
        return org, org, "tentative or unclassified name as deposited"
    harm = inc["organism_deposited"].apply(harmonise)
    inc["species"] = [h[0] for h in harm]
    inc["virus_name"] = [h[1] for h in harm]
    inc["species_status"] = [h[2] for h in harm]
    inc["is_tswv"] = inc["species"] == "Orthotospovirus tomatomaculae"

    # ---- segment assignment ---------------------------------------------
    seg, source, conflict = [], [], []
    for _, r in inc.iterrows():
        q = segment_from_qualifier(r["segment_qualifier"])
        t = segment_from_title(r["definition"])
        g = segment_from_genes(r["genes"], r["products"], r["definition"])
        votes = {x for x in (q, t, g) if x and x != "CONFLICT"}
        conflict.append(len(votes) > 1 or "CONFLICT" in (t, g))
        if q:
            seg.append(q); source.append("segment qualifier")
        elif t and t != "CONFLICT":
            seg.append(t); source.append("definition title")
        elif g and g != "CONFLICT":
            seg.append(g); source.append("gene or product annotation")
        elif r["length"] >= 7000:
            seg.append("L"); source.append("length only (>=7000 nt)")
        else:
            seg.append("unassigned"); source.append("unassigned")
    inc["segment"] = seg
    inc["segment_source"] = source
    inc["segment_conflict"] = conflict

    def complete_like(r):
        if r["segment"] not in COMPLETE_BANDS:
            return False
        lo, hi = COMPLETE_BANDS[r["segment"]]
        return lo <= r["length"] <= hi
    inc["complete_like"] = inc.apply(complete_like, axis=1)
    inc["title_complete"] = inc["definition"].str.contains(
        r"complete (sequence|genome|segment)", case=False)
    inc["partial_title"] = inc["definition"].str.contains(r"partial", case=False)
    inc["unverified"] = inc["definition"].str.contains(r"UNVERIFIED", case=False)
    inc["mag"] = inc["definition"].str.contains(r"\bMAG\b", case=False)

    hc = inc["host"].apply(host_class_and_genus)
    inc["host_class"] = [x[0] for x in hc]
    inc["host_genus"] = [x[1] for x in hc]
    for c in ("collection_year", "submission_year", "locus_year"):
        inc[c] = pd.to_numeric(inc[c], errors="coerce")

    inc.to_csv(root / "data" / "tospoviridae_included_records.csv", index=False)
    exc.to_csv(root / "data" / "tospoviridae_excluded_records.csv", index=False)

    # ---- summary statistics ----------------------------------------------
    def vc(series, n=None):
        s = series.value_counts()
        if n:
            s = s.head(n)
        return {str(k): int(v) for k, v in s.items()}

    def pct(a, b):
        return round(100.0 * a / b, 2) if b else None

    n = len(inc)
    both = inc[(inc["sample_country"] != "") & (inc["submitter_country"] != "")]
    mismatch = both[both["sample_country"] != both["submitter_country"]]
    korea = inc[inc["sample_country"] == "South Korea"]
    seg_counts = vc(inc["segment"])
    complete_by_seg = {}
    for s in ("L", "M", "S", "unassigned"):
        sub = inc[inc["segment"] == s]
        complete_by_seg[s] = {
            "n": len(sub), "complete_like": int(sub["complete_like"].sum()),
            "complete_like_pct": pct(int(sub["complete_like"].sum()), len(sub)),
            "title_complete": int(sub["title_complete"].sum()),
            "median_length": int(sub["length"].median()) if len(sub) else None,
            "length_min": int(sub["length"].min()) if len(sub) else None,
            "length_max": int(sub["length"].max()) if len(sub) else None}
    species_counts = inc.groupby(["species", "virus_name", "species_status"]).size() \
        .sort_values(ascending=False)
    summary = {
        "retrieval_date": RETRIEVAL_DATE, "query": QUERY, "flow": flow,
        "included_n": n,
        "species_n_ictv": int(inc.loc[inc.species_status == "ICTV species", "species"].nunique()),
        "species_n_all_groups": int(inc["species"].nunique()),
        "tentative_n": int((inc.species_status != "ICTV species").sum()),
        "tswv_n": int(inc["is_tswv"].sum()),
        "tswv_pct": pct(int(inc["is_tswv"].sum()), n),
        "top_species": [{"species": k[0], "virus": k[1], "status": k[2],
                         "n": int(v), "pct": pct(int(v), n)}
                        for k, v in species_counts.items()],
        "segment_counts": seg_counts,
        "segment_source": vc(inc["segment_source"]),
        "segment_conflicts": int(inc["segment_conflict"].sum()),
        "complete_by_segment": complete_by_seg,
        "complete_like_total": int(inc["complete_like"].sum()),
        "title_complete_total": int(inc["title_complete"].sum()),
        "partial_title_total": int(inc["partial_title"].sum()),
        "unverified_n": int(inc["unverified"].sum()),
        "mag_n": int(inc["mag"].sum()),
        "proviral_flag_n": int(inc["proviral_flag"].sum()),
        "environmental_flag_n": int(inc["environmental_flag"].sum()),
        "tswv_by_segment": vc(inc.loc[inc.is_tswv, "segment"]),
        "tswv_complete_by_segment": {
            s: int(((inc.segment == s) & inc.is_tswv & inc.complete_like).sum())
            for s in ("L", "M", "S")},
        "host_class": vc(inc["host_class"]),
        "host_missing_n": int((inc["host"] == "").sum()),
        "host_unique_raw": int(inc.loc[inc.host != "", "host"].nunique()),
        "top_host_genera_plant": vc(
            inc.loc[inc.host_class == "plant", "host_genus"], 20),
        "thrips_hosts": vc(inc.loc[inc.host_class == "thrips vector", "host"]),
        "thrips_by_species": vc(inc.loc[inc.host_class == "thrips vector", "species"]),
        "sample_country_top": vc(inc.loc[inc.sample_country != "", "sample_country"], 25),
        "sample_country_n": int(inc.loc[inc.sample_country != "", "sample_country"].nunique()),
        "sample_country_missing": int((inc["sample_country"] == "").sum()),
        "submitter_country_top": vc(
            inc.loc[inc.submitter_country != "", "submitter_country"], 25),
        "submitter_country_missing": int((inc["submitter_country"] == "").sum()),
        "both_country_n": len(both), "mismatch_n": len(mismatch),
        "mismatch_pct": pct(len(mismatch), len(both)),
        "mismatch_top_pairs": [
            {"sample": k[0], "submitter": k[1], "n": int(v)} for k, v in
            mismatch.groupby(["sample_country", "submitter_country"]).size()
            .sort_values(ascending=False).head(15).items()],
        "mismatch_excluding_spain_france": {
            "n": int(len(mismatch[~((mismatch.sample_country == "Spain") &
                                    (mismatch.submitter_country == "France"))])),
            "denominator": int(len(both[~((both.sample_country == "Spain") &
                                          (both.submitter_country == "France"))]))},
        "collection_year_missing": int(inc["collection_year"].isna().sum()),
        "collection_year_min": int(inc["collection_year"].min()),
        "collection_year_max": int(inc["collection_year"].max()),
        "submission_year_missing": int(inc["submission_year"].isna().sum()),
        "submission_year_min": int(inc["submission_year"].min()),
        "submission_year_max": int(inc["submission_year"].max()),
        "collection_by_year": {str(int(k)): int(v) for k, v in
                               inc["collection_year"].value_counts().sort_index().items()},
        "submission_by_year": {str(int(k)): int(v) for k, v in
                               inc["submission_year"].value_counts().sort_index().items()},
        "metadata_completeness": {
            c: {"present": int((inc[c] != "").sum()) if inc[c].dtype == object
                else int(inc[c].notna().sum()),
                "pct": pct(int((inc[c] != "").sum()) if inc[c].dtype == object
                           else int(inc[c].notna().sum()), n)}
            for c in ("host", "sample_country", "collection_date",
                      "submitter_country", "segment_qualifier", "isolate")},
        "korea": {
            "n": len(korea), "pct_of_included": pct(len(korea), n),
            "by_species": vc(korea["species"]),
            "by_segment": vc(korea["segment"]),
            "complete_like_by_segment": {
                s: int(((korea.segment == s) & korea.complete_like).sum())
                for s in ("L", "M", "S")},
            "top_hosts_raw": vc(korea.loc[korea.host != "", "host"], 15),
            "top_host_genera": vc(korea.loc[korea.host_class == "plant", "host_genus"], 15),
            "host_class": vc(korea["host_class"]),
            "collection_by_year": {str(int(k)): int(v) for k, v in
                                   korea["collection_year"].value_counts()
                                   .sort_index().items()},
            "collection_year_missing": int(korea["collection_year"].isna().sum()),
            "submitter_countries": vc(korea["submitter_country"]),
            "both_known_n": int((korea["submitter_country"] != "").sum()),
            "submitter_missing_n": int((korea["submitter_country"] == "").sum()),
            "mismatch_n": int(((korea.sample_country != korea.submitter_country) &
                               (korea.submitter_country != "")).sum()),
        },
        "length_overall": {
            "median": int(inc["length"].median()),
            "q1": int(inc["length"].quantile(0.25)),
            "q3": int(inc["length"].quantile(0.75)),
            "min": int(inc["length"].min()), "max": int(inc["length"].max()),
            "lt_1000_n": int((inc["length"] < 1000).sum()),
            "lt_1000_pct": pct(int((inc["length"] < 1000).sum()), n)},
    }
    # Provisional tripartite sets: same species and isolate name with a
    # complete-like record for each of L, M and S. Isolate names are not
    # unique identifiers, so this is a lower bound style indicator only.
    cl = inc[(inc.complete_like) & (inc.isolate != "")]
    def tripartite(frame):
        groups = frame.groupby(["species", "isolate"])["segment"].agg(set)
        return int(sum(1 for v in groups if {"L", "M", "S"} <= v))
    summary["tripartite_name_groups"] = tripartite(cl)
    summary["tripartite_name_groups_korea"] = tripartite(
        cl[cl.sample_country == "South Korea"])
    summary["tswv_complete_like_pct"] = pct(
        int(inc.loc[inc.is_tswv, "complete_like"].sum()), int(inc.is_tswv.sum()))
    summary["non_tswv_complete_like_pct"] = pct(
        int(inc.loc[~inc.is_tswv, "complete_like"].sum()), int((~inc.is_tswv).sum()))
    lag = inc["submission_year"] - inc["collection_year"]
    summary["submission_lag_years"] = {
        "median": float(lag.median()), "q1": float(lag.quantile(0.25)),
        "q3": float(lag.quantile(0.75)), "over_10_years_n": int((lag > 10).sum())}
    mm = summary["mismatch_excluding_spain_france"]
    mm["pct"] = pct(mm["n"], mm["denominator"])
    # Deposited-name split inside Orthotospovirus hippeflavi, so the
    # manuscript can state spot (deposited) vs ringspot (harmonised).
    hippe = inc[inc["species"] == "Orthotospovirus hippeflavi"]
    summary["hippeflavi_deposited"] = vc(hippe["organism_deposited"])
    summary["hippeflavi_n"] = int(len(hippe))
    # Patent re-detection (common format across the PRISMA manuscripts):
    # patent = PAT division or "patent" in the definition. Sequential
    # PRISMA attribution puts short patent records in the length step,
    # so report the retrieved total as well as the patent-step count.
    patent_rule = (df["division"] == "PAT") | df["definition"].str.contains(
        r"patent", case=False)
    summary["patent_check"] = {
        "retrieved_patent_rule_n": int(patent_rule.sum()),
        "retrieved_pat_division_n": int((df["division"] == "PAT").sum()),
        "excluded_at_length_step_n": int(
            (patent_rule & (df["exclusion_reason"] == "length < 200 nt")).sum()),
        "excluded_at_patent_step_n": int(
            (df["exclusion_reason"] == "patent record").sum()),
        "included_pat_division_n": int((inc["division"] == "PAT").sum()),
        "included_patent_definition_n": int(
            inc["definition"].str.contains(r"patent", case=False).sum()),
        "included_patent_office_definition_n": int(inc["definition"].str.contains(
            r"\b(?:JP|KR|EP|WO|US|CN)\s?\d{6,}", regex=True).sum()),
    }
    assert summary["patent_check"]["included_pat_division_n"] == 0
    assert summary["patent_check"]["included_patent_definition_n"] == 0
    assert summary["patent_check"]["included_patent_office_definition_n"] == 0
    # Country denominator breakdown (common format): mismatch uses
    # both-known records only; missing either field leaves both the
    # numerator and the denominator.
    summary["country_denominator"] = {
        "both_known_n": int(len(both)),
        "sample_only_n": int(((inc["sample_country"] != "") &
                              (inc["submitter_country"] == "")).sum()),
        "submitter_only_n": int(((inc["sample_country"] == "") &
                                 (inc["submitter_country"] != "")).sum()),
        "neither_n": int(((inc["sample_country"] == "") &
                          (inc["submitter_country"] == "")).sum()),
        "reference_mention_sensitivity": "not performed",
    }
    assert sum(v for k, v in summary["country_denominator"].items()
               if k.endswith("_n")) == n
    (root / "data" / "summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    make_tables(root, inc, summary)
    make_figures(root, inc, summary)
    make_supplement(root, inc, exc, summary)
    print(json.dumps({k: summary[k] for k in
                      ("flow", "tswv_n", "tswv_pct", "segment_counts",
                       "complete_by_segment", "mismatch_n", "mismatch_pct")},
                     indent=2))
    return summary

def make_tables(root, inc, S):
    import pandas as pd
    tdir = root / "tables"; tdir.mkdir(exist_ok=True)
    # Table 1: flow and segment completeness
    rows = [["Records retrieved (Tospoviridae[Organism], 2026-12-25)", S["flow"]["retrieved"]],
            ["Duplicate accession.version removed", S["flow"]["duplicate"]],
            ["Excluded, length < 200 nt", S["flow"]["length_lt_200"]],
            ["Excluded, patent record", S["flow"]["patent"]],
            ["Excluded, synthetic or vector construct", S["flow"]["synthetic_vector"]],
            ["Excluded, lineage outside Tospoviridae", S["flow"]["non_tospoviridae"]],
            ["Records included", S["flow"]["included"]]]
    pd.DataFrame(rows, columns=["stage", "n"]).to_csv(
        tdir / "table1_prisma_flow.csv", index=False)
    seg_rows = []
    for s in ("L", "M", "S", "unassigned"):
        d = S["complete_by_segment"][s]
        seg_rows.append([s, d["n"], round(100 * d["n"] / S["included_n"], 2),
                         d["complete_like"], d["complete_like_pct"],
                         d["title_complete"], d["median_length"],
                         d["length_min"], d["length_max"]])
    pd.DataFrame(seg_rows, columns=["segment", "n", "pct_of_included",
                     "complete_like_n", "complete_like_pct_within_segment",
                     "title_complete_n", "median_length_nt",
                     "min_length_nt", "max_length_nt"]).to_csv(
        tdir / "table1_segment_completeness.csv", index=False)
    # Table 2: species
    sp = pd.DataFrame(S["top_species"])
    piv = inc.pivot_table(index="species", columns="segment", values="accession",
                          aggfunc="count", fill_value=0)
    for c in ("L", "M", "S", "unassigned"):
        if c not in piv.columns:
            piv[c] = 0
    comp = inc[inc.complete_like].groupby("species").size().rename("complete_like_n")
    sp = sp.set_index("species").join(piv[["L", "M", "S", "unassigned"]]).join(comp)
    sp["complete_like_n"] = sp["complete_like_n"].fillna(0).astype(int)
    # Loud failure if Table 2 ever stops summing to the manuscript totals
    # (v2 review queried 2,065 vs 2,013; source sum is 2,013).
    assert int(sp["n"].sum()) == S["included_n"], sp["n"].sum()
    assert int(sp["complete_like_n"].sum()) == S["complete_like_total"], \
        sp["complete_like_n"].sum()
    for c in ("L", "M", "S", "unassigned"):
        assert int(sp[c].sum()) == S["segment_counts"][c], (c, sp[c].sum())
    sp.reset_index().to_csv(tdir / "table2_species.csv", index=False)
    # Table 3: countries and mismatch
    ctry = inc[inc.sample_country != ""].groupby("sample_country").agg(
        sample_n=("accession", "count"),
        tswv_n=("is_tswv", "sum"),
        complete_like_n=("complete_like", "sum")).sort_values(
        "sample_n", ascending=False)
    both = inc[(inc.sample_country != "") & (inc.submitter_country != "")]
    mm = both.assign(mm=both.sample_country != both.submitter_country) \
        .groupby("sample_country").agg(both_known_n=("accession", "count"),
                                       mismatch_n=("mm", "sum"))
    ctry = ctry.join(mm)
    ctry["both_known_n"] = ctry["both_known_n"].fillna(0).astype(int)
    ctry["mismatch_n"] = ctry["mismatch_n"].fillna(0).astype(int)
    # Explicit denominator gap: sample records with no parsed submitter
    # country. Table 3 prints this column; it must not stay implicit.
    ctry["submitter_missing_n"] = ctry["sample_n"] - ctry["both_known_n"]
    ctry["mismatch_pct"] = (100 * ctry.mismatch_n / ctry.both_known_n).round(2)
    ctry.reset_index().to_csv(tdir / "table3_countries.csv", index=False)
    pd.DataFrame(S["mismatch_top_pairs"]).to_csv(
        tdir / "table3_mismatch_pairs.csv", index=False)
    # Table 4: hosts and metadata
    pd.DataFrame([{"host_genus": k, "n": v} for k, v in
                  S["top_host_genera_plant"].items()]).to_csv(
        tdir / "table4_host_genera.csv", index=False)
    pd.DataFrame([{"field": k, "present_n": v["present"], "present_pct": v["pct"]}
                  for k, v in S["metadata_completeness"].items()]).to_csv(
        tdir / "table4_metadata_completeness.csv", index=False)
    korea = inc[inc.sample_country == "South Korea"]
    korea.to_csv(tdir / "table_korea_records.csv", index=False)

def make_supplement(root, inc, exc, S):
    import pandas as pd
    cols = ["accession", "version", "organism_deposited", "species", "virus_name",
            "species_status", "segment", "segment_source", "segment_conflict",
            "length", "complete_like", "title_complete", "definition", "host",
            "host_class", "host_genus", "geo_loc_name", "sample_country",
            "collection_date", "collection_year", "isolate", "submitter_country",
            "submitter_affiliation", "submission_date", "submission_year",
            "genes", "products", "proviral_flag", "environmental_flag",
            "unverified", "mag", "division", "taxon_id"]
    with pd.ExcelWriter(root / "Supplementary_Tables_Tospoviridae_PRISMA.xlsx",
                        engine="openpyxl") as xl:
        pd.DataFrame([{"metric": k, "value": json.dumps(v, ensure_ascii=False)
                       if isinstance(v, (dict, list)) else v}
                      for k, v in S.items() if k != "top_species"]).to_excel(
            xl, sheet_name="S1_summary", index=False)
        inc[cols].to_excel(xl, sheet_name="S2_included_records", index=False)
        exc[["accession", "version", "organism_deposited", "length", "definition",
             "division", "exclusion_reason"]].to_excel(
            xl, sheet_name="S3_excluded_records", index=False)
        # Full Table 2 source (segment split + complete-like), not only
        # species counts, so the supplement sums to the manuscript total.
        pd.read_csv(root / "tables" / "table2_species.csv").to_excel(
            xl, sheet_name="S4_species", index=False)
        pd.read_csv(root / "tables" / "table3_countries.csv").to_excel(
            xl, sheet_name="S5_countries", index=False)
        pd.DataFrame(S["mismatch_top_pairs"]).to_excel(
            xl, sheet_name="S6_mismatch_pairs", index=False)
        inc[inc.sample_country == "South Korea"][cols].to_excel(
            xl, sheet_name="S7_korea_records", index=False)
        pd.DataFrame([{"deposited_name": k, "species": v[0], "virus_name": v[1]}
                      for k, v in sorted(SPECIES_MAP.items())]).to_excel(
            xl, sheet_name="S8_name_mapping", index=False)

SEG_COLORS = {"L": "#2E5E7E", "M": "#C47B3A", "S": "#5B8C5A", "unassigned": "#B9B9B9"}

def _panel(ax, label, title):
    ax.set_title(f"{label}  {title}", loc="left", fontsize=10,
                 fontweight="bold", pad=8)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.tick_params(labelsize=8)

def make_figures(root, inc, S):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.linewidth": 0.8})
    fdir = root / "figures"; fdir.mkdir(exist_ok=True)
    n = S["included_n"]

    # Figure 1: flow + segment composition + assignment source
    fig, axes = plt.subplots(1, 3, figsize=(7.8, 3.6),
                             gridspec_kw={"width_ratios": [1.15, 1, 1]})
    ax = axes[0]; ax.axis("off")
    _panel(ax, "A", "Record selection")
    steps = [(f"Retrieved\n{S['flow']['retrieved']:,}", "#DCE7EF"),
             (f"Excluded:\n<200 nt ({S['flow']['length_lt_200']:,}); "
              f"patent ({S['flow']['patent']:,})\n"
              f"duplicate ({S['flow']['duplicate']}); "
              f"synthetic/vector ({S['flow']['synthetic_vector']})\n"
              f"non-Tospoviridae ({S['flow']['non_tospoviridae']})", "#F3E2D3"),
             (f"Included\n{n:,}", "#DDE8DD")]
    for i, (txt, col) in enumerate(steps):
        y = 0.82 - i * 0.34
        ax.add_patch(plt.Rectangle((0.05, y - 0.13), 0.9, 0.26, facecolor=col,
                                   edgecolor="#555555", linewidth=0.8,
                                   transform=ax.transAxes))
        ax.text(0.5, y, txt, ha="center", va="center", fontsize=8,
                transform=ax.transAxes)
        if i < 2:
            ax.annotate("", xy=(0.5, y - 0.20), xytext=(0.5, y - 0.14),
                        xycoords=ax.transAxes,
                        arrowprops=dict(arrowstyle="->", lw=1.0))
    ax = axes[1]
    _panel(ax, "B", "Records by segment")
    order = ["S", "M", "L", "unassigned"]
    vals = [S["segment_counts"].get(s, 0) for s in order]
    bars = ax.bar(order, vals, color=[SEG_COLORS[s] for s in order])
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v, f"{v:,}\n{100*v/n:.1f}%",
                ha="center", va="bottom", fontsize=8)
    ax.set_ylabel("Records", fontsize=9); ax.set_ylim(0, max(vals) * 1.22)
    plt.setp(ax.get_xticklabels(), rotation=25, ha="right")
    ax = axes[2]
    _panel(ax, "C", "Assignment source")
    src = S["segment_source"]
    labels = list(src.keys()); vals = list(src.values())
    bars = ax.barh(labels[::-1], vals[::-1], color="#7A9BB5")
    for b, v in zip(bars, vals[::-1]):
        ax.text(v, b.get_y() + b.get_height() / 2, f" {v:,}", va="center", fontsize=8)
    ax.set_xlabel("Records", fontsize=9); ax.set_xlim(0, max(vals) * 1.25)
    fig.tight_layout(); fig.savefig(fdir / "Figure1_selection_segments.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # Figure 2: species stacked by segment + TSWV share
    top = S["top_species"][:12]
    fig, axes = plt.subplots(1, 2, figsize=(7.8, 4.2),
                             gridspec_kw={"width_ratios": [1.7, 1]})
    ax = axes[0]
    _panel(ax, "A", "Species by segment")
    # Figure labels use sentence case uniformly (initial capital for every
    # virus name). Prose keeps ICTV virus-name capitalisation, where only
    # genus-derived names such as Impatiens/Capsicum are capitalised.
    def _label(v):
        return v[:1].upper() + v[1:]
    names = [f"{_label(t['virus'])}\n({t['species'].replace('Orthotospovirus ', 'O. ')})"
             if t["status"] == "ICTV species" else t["species"] for t in top]
    y = np.arange(len(top))[::-1]
    left = np.zeros(len(top))
    for s in ("L", "M", "S", "unassigned"):
        vals = np.array([int(((inc.species == t["species"]) &
                               (inc.segment == s)).sum()) for t in top])
        ax.barh(y, vals, left=left, color=SEG_COLORS[s], label=s)
        left += vals
    ax.set_yticks(y); ax.set_yticklabels(names, fontsize=7.5)
    ax.set_xlabel("Records", fontsize=9)
    ax.legend(title="Segment", fontsize=8, title_fontsize=8, frameon=False,
              loc="lower right")
    for yi, t in zip(y, top):
        ax.text(t["n"], yi, f" {t['n']:,} ({t['pct']:.1f}%)", va="center", fontsize=8)
    ax.set_xlim(0, max(t["n"] for t in top) * 1.28)
    ax = axes[1]
    _panel(ax, "B", "TSWV share by segment")
    segs = ["L", "M", "S", "unassigned"]
    shares = []
    for s in segs:
        sub = inc[inc.segment == s]
        shares.append(100 * sub.is_tswv.mean() if len(sub) else 0)
    bars = ax.bar(segs, shares, color=[SEG_COLORS[s] for s in segs])
    for b, v in zip(bars, shares):
        ax.text(b.get_x() + b.get_width() / 2, v, f"{v:.1f}%", ha="center",
                va="bottom", fontsize=9)
    ax.set_ylabel("TSWV records (%)", fontsize=9); ax.set_ylim(0, 105)
    fig.tight_layout(); fig.savefig(fdir / "Figure2_species.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # Figure 3: length distributions + completeness
    fig, axes = plt.subplots(1, 3, figsize=(7.8, 3.8))
    ax = axes[0]
    _panel(ax, "A", "Length distribution")
    bins = np.arange(0, 9600, 250)
    for s in ("S", "M", "L"):
        ax.hist(inc.loc[inc.segment == s, "length"], bins=bins,
                color=SEG_COLORS[s], alpha=0.75, label=s)
    ax.set_xlabel("Length (nt)", fontsize=9); ax.set_ylabel("Records", fontsize=9)
    ax.legend(title="Segment", fontsize=8, title_fontsize=8, frameon=False)
    ax = axes[1]
    _panel(ax, "B", "Length by segment")
    data = [inc.loc[inc.segment == s, "length"] for s in ("S", "M", "L")]
    bp = ax.boxplot(data, labels=["S", "M", "L"], patch_artist=True,
                    showfliers=False, medianprops=dict(color="black"))
    for patch, s in zip(bp["boxes"], ("S", "M", "L")):
        patch.set_facecolor(SEG_COLORS[s]); patch.set_alpha(0.65)
    for s, (lo, hi) in COMPLETE_BANDS.items():
        x = ("S", "M", "L").index(s) + 1
        ax.plot([x - 0.3, x + 0.3], [lo, lo], color="black", lw=1.2)
        ax.plot([x - 0.3, x + 0.3], [hi, hi], color="black", lw=1.2)
    ax.set_ylabel("Length (nt)", fontsize=9)
    ax.text(0.02, 0.96, "black ticks: complete-like band", transform=ax.transAxes,
            fontsize=7.5, va="top")
    ax = axes[2]
    _panel(ax, "C", "Complete-like records")
    segs = ["L", "M", "S"]
    total = [S["complete_by_segment"][s]["n"] for s in segs]
    comp = [S["complete_by_segment"][s]["complete_like"] for s in segs]
    x = np.arange(len(segs))
    ax.bar(x, total, color="#D9D9D9", label="All records in segment")
    ax.bar(x, comp, color=[SEG_COLORS[s] for s in segs], label="Complete-like")
    for xi, c, t in zip(x, comp, total):
        ax.text(xi, c, f"{c:,}\n{100*c/t:.1f}%", ha="center", va="bottom", fontsize=8)
    ax.set_xticks(x); ax.set_xticklabels(segs)
    ax.set_ylabel("Records", fontsize=9); ax.set_ylim(0, max(total) * 1.25)
    ax.legend(fontsize=7.5, frameon=False)
    fig.tight_layout(); fig.savefig(fdir / "Figure3_length_completeness.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # Figure 4: geography, mismatch, metadata
    fig, axes = plt.subplots(1, 3, figsize=(7.8, 4.0))
    ax = axes[0]
    _panel(ax, "A", "Sample country (top 12)")
    top_c = list(S["sample_country_top"].items())[:12]
    bars = ax.barh([k for k, _ in top_c][::-1], [v for _, v in top_c][::-1],
                   color="#7A9BB5")
    for b, (_, v) in zip(bars, top_c[::-1]):
        ax.text(v, b.get_y() + b.get_height() / 2, f" {v:,}", va="center", fontsize=8)
    ax.set_xlabel("Records", fontsize=9)
    ax.set_xlim(0, max(v for _, v in top_c) * 1.25)
    ax = axes[1]
    _panel(ax, "B", "Country mismatch")
    pairs = S["mismatch_top_pairs"][:8]
    labels = [f"{p['sample']} / {p['submitter']}" for p in pairs]
    bars = ax.barh(labels[::-1], [p["n"] for p in pairs][::-1], color="#C47B3A")
    for b, p in zip(bars, pairs[::-1]):
        ax.text(p["n"], b.get_y() + b.get_height() / 2, f" {p['n']:,}",
                va="center", fontsize=8)
    ax.set_xlabel("Mismatched records (sample / submitter)", fontsize=8)
    ax.set_xlim(0, max(p["n"] for p in pairs) * 1.3)
    ax = axes[2]
    _panel(ax, "C", "Metadata completeness")
    meta = S["metadata_completeness"]
    fields = ["host", "sample_country", "collection_date", "submitter_country",
              "segment_qualifier", "isolate"]
    nice = ["Host", "Sample country", "Collection date", "Submitter country",
            "Segment qualifier", "Isolate"]
    vals = [meta[f]["pct"] for f in fields]
    bars = ax.barh(nice[::-1], vals[::-1], color="#5B8C5A")
    for b, v in zip(bars, vals[::-1]):
        ax.text(v, b.get_y() + b.get_height() / 2, f" {v:.1f}%", va="center", fontsize=8)
    ax.set_xlabel("Records with field present (%)", fontsize=9)
    ax.set_xlim(0, 118)
    fig.tight_layout(); fig.savefig(fdir / "Figure4_geography_metadata.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # Figure 5: hosts
    fig, axes = plt.subplots(1, 3, figsize=(7.8, 4.0),
                             gridspec_kw={"width_ratios": [0.9, 1.3, 1]})
    ax = axes[0]
    _panel(ax, "A", "Host class")
    hc = S["host_class"]
    # One Plant bar (total as in text/Table 4), stacked by whether a genus
    # could be mapped. v1 drew 7,480 and 224 as separate classes with no
    # total, so the figure did not visibly sum to the 7,704 plant records.
    plant_mapped = hc.get("plant", 0)
    plant_common = hc.get("plant (common name only)", 0)
    plant_total = plant_mapped + plant_common
    cats = ["Host missing", "Thrips vector", "Plant"]
    y = np.arange(len(cats))
    ax.barh(y[2], plant_mapped, color="#5B8C5A",
            label=f"Genus mapped ({plant_mapped:,})")
    ax.barh(y[2], plant_common, left=plant_mapped, color="#B7D3B7",
            label=f"Common name only ({plant_common:,})")
    ax.barh(y[1], hc.get("thrips vector", 0), color="#C47B3A")
    ax.barh(y[0], hc.get("missing", 0), color="#B9B9B9")
    ax.set_yticks(y); ax.set_yticklabels(cats)
    for yi, v in zip(y, (hc.get("missing", 0), hc.get("thrips vector", 0),
                         plant_total)):
        ax.text(v, yi, f" {v:,}", va="center", fontsize=8)
    ax.legend(fontsize=6.5, frameon=True, facecolor="white",
              framealpha=0.9, edgecolor="none", loc="center right",
              bbox_to_anchor=(1.02, 0.40), handlelength=1.0,
              borderaxespad=0)
    ax.set_xlabel("Records", fontsize=9); ax.set_xlim(0, plant_total * 1.32)
    ax.set_xticks([0, 4000, 8000])
    ax = axes[1]
    _panel(ax, "B", "Plant host genera")
    top_h = list(S["top_host_genera_plant"].items())[:12]
    bars = ax.barh([k for k, _ in top_h][::-1], [v for _, v in top_h][::-1],
                   color="#5B8C5A")
    for b, (_, v) in zip(bars, top_h[::-1]):
        ax.text(v, b.get_y() + b.get_height() / 2, f" {v:,}", va="center", fontsize=8)
    ax.set_xlabel("Records", fontsize=9)
    ax.set_xlim(0, max(v for _, v in top_h) * 1.25)
    ax = axes[2]
    _panel(ax, "C", "Thrips hosts")
    th = list(S["thrips_hosts"].items())
    bars = ax.barh([k for k, _ in th][::-1], [v for _, v in th][::-1],
                   color="#C47B3A")
    for b, (_, v) in zip(bars, th[::-1]):
        ax.text(v, b.get_y() + b.get_height() / 2, f" {v}", va="center", fontsize=8)
    ax.set_xlabel("Records", fontsize=9)
    ax.set_xlim(0, max(v for _, v in th) * 1.3)
    fig.tight_layout(); fig.savefig(fdir / "Figure5_hosts.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # Figure 6: time + Korea
    fig, axes = plt.subplots(1, 3, figsize=(7.8, 3.9))
    ax = axes[0]
    _panel(ax, "A", "Collection and submission")
    for key, col, lab in (("collection_by_year", "#2E5E7E", "Collection year"),
                          ("submission_by_year", "#C47B3A", "Submission year")):
        yrs = sorted((int(y), c) for y, c in S[key].items() if int(y) >= 1990)
        ax.plot([y for y, _ in yrs], [c for _, c in yrs], color=col,
                marker="o", ms=3, lw=1.4, label=lab)
    ax.set_xlabel("Year", fontsize=9); ax.set_ylabel("Records", fontsize=9)
    ax.legend(fontsize=8, frameon=False)
    ax = axes[1]
    _panel(ax, "B", "Complete-like by period")
    periods = [(1990, 2004), (2005, 2009), (2010, 2014), (2015, 2019),
               (2020, 2022), (2023, 2026)]
    labels, shares, counts = [], [], []
    for lo, hi in periods:
        sub = inc[(inc.submission_year >= lo) & (inc.submission_year <= hi)]
        labels.append(f"{lo}–{hi}"); counts.append(len(sub))
        shares.append(100 * sub.complete_like.mean() if len(sub) else 0)
    bars = ax.bar(labels, shares, color="#7A9BB5")
    for b, v, c in zip(bars, shares, counts):
        ax.text(b.get_x() + b.get_width() / 2, v, f"{v:.1f}%\nn={c:,}",
                ha="center", va="bottom", fontsize=7.5)
    ax.set_ylabel("Complete-like records (%)", fontsize=9)
    ax.set_ylim(0, max(shares) * 1.3 if shares else 1)
    plt.setp(ax.get_xticklabels(), rotation=30, ha="right")
    ax = axes[2]
    _panel(ax, "C", "South Korea collection")
    ky = sorted((int(y), c) for y, c in S["korea"]["collection_by_year"].items())
    ax.bar([y for y, _ in ky], [c for _, c in ky], color="#5B8C5A")
    ax.set_xlabel("Collection year", fontsize=9); ax.set_ylabel("Records", fontsize=9)
    fig.tight_layout(); fig.savefig(fdir / "Figure6_time_korea.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-download", action="store_true")
    ap.add_argument("--analyze", action="store_true", help="analyse existing raw CSV")
    args = ap.parse_args()
    if args.analyze:
        analyze()
        return
    if args.skip_download:
        print("skip-download: raw CSV already present")
        return
    records, log = download()
    with open(OUT / "tospoviridae_raw_records.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, extrasaction="ignore")
        w.writeheader()
        w.writerows(records)
    print(json.dumps(log, indent=2))

if __name__ == "__main__":
    main()
