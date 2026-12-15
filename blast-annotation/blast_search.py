"""BLASTp search of a query protein against Swiss-Prot, with annotation table.

Usage:  python blast_search.py
Outputs (in output/):
  blast_raw.xml, blast_hits.csv, search_parameters.json, interpretation_draft.md
And in repo root: annotation_table.csv
"""
import csv, json, datetime, urllib.request
from pathlib import Path
from Bio import SeqIO
from Bio.Blast import NCBIWWW, NCBIXML

PROGRAM, DATABASE = "blastp", "swissprot"
EVALUE, HITLIST = 1e-5, 20
TOP_N = 10  # rows in annotation table

out = Path("output"); out.mkdir(exist_ok=True)
record = SeqIO.read("query.fasta", "fasta")

print("Running BLAST on NCBI (takes 1-3 minutes)...")
handle = NCBIWWW.qblast(PROGRAM, DATABASE, record.format("fasta"),
                        expect=EVALUE, hitlist_size=HITLIST)
xml = handle.read()
(out / "blast_raw.xml").write_text(xml)

params = {
    "date": datetime.date.today().isoformat(),
    "program": PROGRAM, "database": DATABASE,
    "evalue_threshold": EVALUE, "hitlist_size": HITLIST,
    "organism_filter": "none", "matrix": "BLOSUM62 (default)",
    "query_id": record.id, "query_length_aa": len(record.seq),
}
(out / "search_parameters.json").write_text(json.dumps(params, indent=2))

blast = NCBIXML.read(open(out / "blast_raw.xml"))
rows = []
for aln in blast.alignments:
    h = aln.hsps[0]
    rows.append({
        "accession": aln.accession,
        "description": aln.hit_def[:120],
        "bit_score": round(h.bits, 1),
        "evalue": h.expect,
        "percent_identity": round(100 * h.identities / h.align_length, 1),
        "query_coverage": round(100 * (h.query_end - h.query_start + 1) / blast.query_length, 1),
    })

with open(out / "blast_hits.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=rows[0].keys()); w.writeheader(); w.writerows(rows)

def uniprot(acc):
    try:
        with urllib.request.urlopen(f"https://rest.uniprot.org/uniprotkb/{acc}.json", timeout=20) as r:
            d = json.load(r)
        name = d["proteinDescription"].get("recommendedName", {}).get("fullName", {}).get("value", "")
        gene = d.get("genes", [{}])[0].get("geneName", {}).get("value", "")
        org = d["organism"]["scientificName"]
        func = next((c["texts"][0]["value"] for c in d.get("comments", [])
                     if c["commentType"] == "FUNCTION"), "")
        return name, gene, org, func[:250]
    except Exception:
        return "", "", "", ""

cols = ["accession", "protein_name", "gene", "organism", "percent_identity",
        "query_coverage", "evalue", "bit_score", "function_UniProt", "note"]
table = []
for r in rows[:TOP_N]:
    name, gene, org, func = uniprot(r["accession"])
    pid = r["percent_identity"]
    if pid >= 90: note = "Near-identical: very likely the same protein (ortholog)"
    elif pid >= 50: note = "Close homolog: likely ortholog or paralog"
    elif pid >= 30: note = "Distant homolog: shared family/domain"
    else: note = "Weak similarity: treat cautiously"
    table.append({"accession": r["accession"], "protein_name": name or r["description"],
                  "gene": gene, "organism": org, "percent_identity": pid,
                  "query_coverage": r["query_coverage"], "evalue": r["evalue"],
                  "bit_score": r["bit_score"], "function_UniProt": func, "note": note})

with open("annotation_table.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols); w.writeheader(); w.writerows(table)

# Draft interpretation: REVIEW AND EDIT before submitting
orgs = sorted({t["organism"] for t in table if t["organism"]})
hi = sum(t["percent_identity"] >= 90 for t in table)
mid = sum(30 <= t["percent_identity"] < 90 for t in table)
(out / "interpretation_draft.md").write_text(
f"""# Interpretation (draft, edit me)

Query: {record.id} ({len(record.seq)} aa). {len(rows)} hits returned at E <= {EVALUE}.

Of the top {len(table)} hits, {hi} have >=90% identity (likely orthologs) and {mid} have 30-89% identity (homologs/paralogs).
Organisms in the top hits: {', '.join(orgs)}.

TODO (write 2-3 sentences yourself): what does the pattern mean? e.g. is the protein
highly conserved across mammals? Do the lower-identity hits look like family members
(e.g. IGF-1, IGF-2, relaxin)? Which hit is the best match and why (E-value, coverage)?
""")
print("Done. Check output/ and annotation_table.csv")
