# Orphan Finder: Rare-Disease Variant-to-Therapy Matchmaker

Compact three-agent pipeline that ranks variants, gathers PubMed evidence, and searches ClinicalTrials.gov to produce a clinician-style brief with an auditable trace.

## Agents & Flow
- Orchestrator: loads inputs, manages cache/run folders, drives agents, writes artifacts.
- VariantPrioritizer: queries ClinVar per variant; scores S + P + R (significance, phenotype overlap, rarity penalty); returns top two.
- EvidenceSynthesizer: queries PubMed for the top variants; selects up to 2 PMIDs and writes inline syntheses [PMID:####].
- TrialMatcher: uses the best variant; expands queries with phenotype hint and gene-targeted drugs; queries ClinicalTrials.gov, filters to recruiting/enrolling, prefers interventional, and returns the best NCT (or "none found").
- Logging: every tool call and selection step is recorded in run.jsonl with timestamp, agent, tool/step, input/output digests, latency, and seed.

## Requirements
- Python 3.10+
- Install dependencies for the shared action space:
  ```bash
  pip install -r ls_action_space/requirements.txt
  ```
- Environment (optional but recommended for NCBI rate limits): set ENTREZ_EMAIL and NCBI_API_KEY.

## Usage
Run the pipeline from the repo root:
```bash
python main.py \
  --variants variants.csv \
  --phenotypes phenotype_keywords.txt \
  --outdir runs \
  --seed 42
```

## Outputs (per run)
- report.md: clinician-style brief (top variants, evidence with PMIDs, trial match or "none found").
- ranked_variants.csv: top-two table with scores and rationales.
- run.jsonl: append-only audit log of all tool calls and decisions.
- runs/<run_id>/cache/: cached tool responses to reduce latency and ensure repeatability.

## Notes
- Deterministic ordering comes from the fixed seed and stable tie-breakers.
- Evidence PMIDs and trial NCTs in the report are traceable to the same run's run.jsonl.
- If you add more labeled cases, you can benchmark by comparing variant ranks, evidence picks, and trial matches against expert adjudication; with larger datasets, track precision/recall and stability across seeds/cache states.
