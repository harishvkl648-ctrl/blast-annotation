# Database search and annotation: human insulin

## Query
Human insulin precursor (UniProt P01308, 110 aa), saved in `query.fasta`.
Chosen because it is a small, well-characterised protein with known homologs
(other mammals, plus paralogs like IGF-1/IGF-2), so hits are easy to interpret.

## Search parameters
Recorded exactly in `output/search_parameters.json`.
- Tool: NCBI BLASTp (via Biopython `NCBIWWW.qblast`)
- Database: Swiss-Prot (curated, reviewed entries)
- E-value threshold: 1e-5, max 20 hits, BLOSUM62, no organism filter
- Date run: see `search_parameters.json`

## Decisions
- Swiss-Prot instead of nr: cleaner, manually curated hits, easier to annotate.
- Kept the analysis small: top 10 hits annotated, no extra scope.

## How to run
```
pip install -r requirements.txt
python blast_search.py
```
Needs internet (NCBI BLAST + UniProt REST). Takes 1-3 minutes.

## Files
- `output/blast_raw.xml`: raw BLAST result
- `output/blast_hits.csv`: all hits (identity, coverage, E-value, bit score)
- `output/search_parameters.json`: search parameters
- `annotation_table.csv`: annotation of the top 10 matches (name, organism, function from UniProt, note)
- `output/interpretation_draft.md`: interpretation of the hits

## Interpretation summary
(Paste your 2-3 sentence summary here after running the script.)
