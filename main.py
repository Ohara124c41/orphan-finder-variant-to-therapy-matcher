import argparse
import csv
import json
import os
import random
import sys
import time
from datetime import datetime
from typing import Dict, List, Tuple

import report
from logging_utils import JSONLLogger

# set this to the path containing the "ls_action_space" package
sys.path.append("/workspace/code")

# tools for querying ClinVar, PubMed, ClinTrials
from ls_action_space.action_space import (  # noqa: E402
    query_clinicaltrials,
    query_clinvar,
    query_pubmed,
)


def demonstrate_tool_usage() -> None:
    print("\n" + "=" * 50)
    print("DEMONSTRATING TOOL USAGE (from tools.py)")
    print("=" * 50)

    # 1. Example: query_clinvar
    print("\n🔍 1. Calling query_clinvar('rs113993960')...")
    clinvar_result = query_clinvar("rs113993960")
    print("ClinVar Result:")
    print(json.dumps(clinvar_result, indent=2))

    # 2. Example: query_pubmed
    print("\n🔍 2. Calling query_pubmed('CFTR cystic fibrosis')...")
    pubmed_result = query_pubmed("CFTR cystic fibrosis")
    print("PubMed Result:")
    print(json.dumps(pubmed_result, indent=2))

    # 3. Example: query_clinicaltrials
    print("\n🔍 3. Calling query_clinicaltrials('CFTR cystic fibrosis')...")
    trials_result = query_clinicaltrials("CFTR cystic fibrosis")
    print("ClinicalTrials.gov Result:")
    print(json.dumps(trials_result, indent=2))
    print("=" * 50)
    print("END OF DEMONSTRATION")
    print("=" * 50 + "\n")


def _safe_cache_key(val: str) -> str:
    """Create a filesystem-safe cache key."""
    return "".join([c if (c.isalnum() or c in "-_.") else "_" for c in val])[:120]


class VariantPrioritizer:
    """Ranks variants using ClinVar and a simple rubric."""

    CLINSIG_MAP = {
        "Pathogenic": 3,
        "Likely pathogenic": 2,
        "Uncertain significance": 1,
        "Likely benign": 0,
        "Benign": 0,
    }
    REVIEW_STRENGTH = {
        "practice_guideline": 5,
        "reviewed_by_expert_panel": 4,
        "criteria_provided_multiple_submitters_no_conflicts": 3,
        "criteria_provided_single_submitter": 2,
        "other": 1,
        "unknown": 0,
    }

    def __init__(self, logger: JSONLLogger, cache_dir: str):
        self.logger = logger
        self.cache_dir = cache_dir

    def _fetch_clinvar(self, variant: str) -> Dict:
        cache_path = os.path.join(self.cache_dir, f"clinvar_{variant}.json")

        if os.path.exists(cache_path):
            with open(cache_path, "r", encoding="utf-8") as fh:
                cv = json.load(fh)
            self.logger.log_action(
                agent="VariantPrioritizer",
                tool="query_clinvar",
                target=variant,
                inputs={"variant": variant},
                outputs={"ok": True, "cached": True, "linked_pmids": cv.get("linked_pmids", [])},
                latency_ms=0,
            )
            return cv

        t0 = time.time()
        try:
            cv = query_clinvar(variant)
            latency = int((time.time() - t0) * 1000)
            with open(cache_path, "w", encoding="utf-8") as fh:
                json.dump(cv, fh)
            self.logger.log_action(
                agent="VariantPrioritizer",
                tool="query_clinvar",
                target=variant,
                inputs={"variant": variant},
                outputs={
                    "ok": True,
                    "linked_pmids": cv.get("linked_pmids", []),
                    "keys": list(cv.keys())[:6],
                },
                latency_ms=latency,
            )
            return cv
        except Exception as exc:  # pragma: no cover - defensive logging
            latency = int((time.time() - t0) * 1000)
            self.logger.log_action(
                agent="VariantPrioritizer",
                tool="query_clinvar",
                target=variant,
                inputs={"variant": variant},
                outputs={"ok": False, "error": str(exc)[:120]},
                latency_ms=latency,
            )
            return {}

    def _score_variant(self, cv: Dict, keywords: List[str]) -> Tuple[int, int, int, int, int, str, str, str]:
        clinsig = cv.get("clinical_significance", "") or ""
        review = cv.get("review_status", "") or "unknown"

        conds = cv.get("conditions")
        if isinstance(conds, list):
            cond_text = " ; ".join([str(x) for x in conds if x])
        elif isinstance(conds, str):
            cond_text = conds
        else:
            cond_text = ""

        hay = cond_text.lower()
        seen = set()
        hits = 0
        for kw in keywords:
            kk = kw.lower().strip()
            if kk and kk not in seen and kk in hay:
                hits += 1
                seen.add(kk)
        P = min(hits, 2)

        af_map = cv.get("allele_frequencies")
        R = 0
        if isinstance(af_map, dict):
            for val in af_map.values():
                try:
                    if val is not None and float(val) > 0.01:
                        R = -1
                        break
                except Exception:
                    pass

        S = self.CLINSIG_MAP.get(clinsig, 0)
        total = int(S + P + R)

        pm = cv.get("linked_pmids")
        linked_pmids_count = len(pm) if isinstance(pm, list) else 0

        parts = []
        parts.append(
            "ClinVar pathogenic"
            if S == 3
            else "ClinVar likely pathogenic"
            if S == 2
            else "ClinVar uncertain significance"
            if S == 1
            else "ClinVar benign/unknown"
        )
        parts.append("phenotype overlap present" if P > 0 else "no phenotype overlap")
        parts.append("common AF (>1%)" if R == -1 else "no AF >1%")
        rationale = "; ".join(parts)

        return total, S, P, R, linked_pmids_count, cond_text, rationale, review

    def prioritize(self, variants_rows: List[Dict], keywords: List[str]) -> List[Dict]:
        scored = []
        for row in variants_rows:
            vstr = row["variant"]
            cv = self._fetch_clinvar(vstr)

            total, S, P, R, linked_pmids_count, cond_text, rationale, review = self._score_variant(cv, keywords)

            scored.append(
                {
                    "gene": row["gene"],
                    "variant": row["variant"],
                    "zygosity": row["zygosity"],
                    "score": total,
                    "components": {"sig": S, "pheno": P, "rarity": R},
                    "rationale": rationale,
                    "clinvar_review_status": review,
                    "clinvar_linked_pmids_count": linked_pmids_count,
                    "conditions_text": cond_text,
                }
            )

        top_variants = sorted(
            scored,
            key=lambda x: (
                -x["score"],
                -self.REVIEW_STRENGTH.get(x.get("clinvar_review_status") or "unknown", self.REVIEW_STRENGTH["other"]),
                -int(x.get("clinvar_linked_pmids_count", 0)),
                x.get("gene", ""),
                x.get("variant", ""),
            ),
        )[:2]

        self.logger.log_action(
            agent="VariantPrioritizer",
            tool="select_top2",
            target="ranking",
            inputs={"candidates_considered": len(scored)},
            outputs={"top2": [{"gene": v["gene"], "variant": v["variant"], "score": v["score"]} for v in top_variants]},
            latency_ms=0,
        )
        return top_variants


class EvidenceSynthesizer:
    """Retrieves PubMed evidence and selects PMIDs."""

    def __init__(self, logger: JSONLLogger, cache_dir: str):
        self.logger = logger
        self.cache_dir = cache_dir

    def _extract_pmids(self, pubs: List[Dict]) -> List[str]:
        pmids = []
        for p in pubs:
            if isinstance(p, dict) and "pmid" in p:
                pmid = str(p.get("pmid") or "").strip()
                if pmid:
                    pmids.append(pmid)
        return pmids

    def _query_pubmed(self, query: str) -> List[Dict]:
        pub_key = _safe_cache_key(query)
        pm_cache = os.path.join(self.cache_dir, f"pubmed_{pub_key}.json")

        if os.path.exists(pm_cache):
            with open(pm_cache, "r", encoding="utf-8") as fh:
                pubs = json.load(fh)
            pmids = self._extract_pmids(pubs)
            self.logger.log_action(
                agent="EvidenceSynthesizer",
                tool="query_pubmed",
                target=query,
                inputs={"query": query},
                outputs={
                    "ok": True,
                    "cached": True,
                    "pmids_count": len(pmids),
                    "pmids_first5": pmids[:5],
                },
                latency_ms=0,
            )
            return pubs

        t0 = time.time()
        try:
            pubs = query_pubmed(query)
            latency = int((time.time() - t0) * 1000)
            with open(pm_cache, "w", encoding="utf-8") as fh:
                json.dump(pubs, fh)
            pmids = self._extract_pmids(pubs)
            self.logger.log_action(
                agent="EvidenceSynthesizer",
                tool="query_pubmed",
                target=query,
                inputs={"query": query},
                outputs={"ok": True, "pmids_count": len(pmids), "pmids_first5": pmids[:5]},
                latency_ms=latency,
            )
            return pubs
        except Exception as exc:  # pragma: no cover - defensive logging
            latency = int((time.time() - t0) * 1000)
            self.logger.log_action(
                agent="EvidenceSynthesizer",
                tool="query_pubmed",
                target=query,
                inputs={"query": query},
                outputs={"ok": False, "error": str(exc)[:120]},
                latency_ms=latency,
            )
            return []

    def _build_query(self, variant: Dict, keywords: List[str]) -> str:
        gene = variant["gene"]
        var = variant["variant"]
        query = f"{gene} {var}"
        if variant["components"].get("pheno", 0) > 0:
            ct = (variant.get("conditions_text") or "").lower()
            for kw in keywords:
                if kw.lower() in ct:
                    query = f"{gene} {var} {kw}"
                    break
        return query

    def synthesize(self, top_variants: List[Dict], keywords: List[str]) -> Tuple[List[str], Dict[str, str]]:
        selected_pmids: List[str] = []
        pmid_syntheses: Dict[str, str] = {}
        per_variant_pick: Dict[str, str] = {}

        for v in top_variants:
            if len(selected_pmids) >= 2:
                break
            query = self._build_query(v, keywords)
            pubs = self._query_pubmed(query)

            pmid_picked = None
            for it in sorted([p for p in pubs if isinstance(p, dict) and "pmid" in p], key=lambda r: str(r.get("pmid", ""))):
                if len(selected_pmids) >= 2:
                    break
                pmid = str(it.get("pmid", ""))
                if pmid and pmid not in selected_pmids:
                    selected_pmids.append(pmid)
                    pmid_syntheses[pmid] = f"{v['gene']} {v['variant']} supported by title/abstract signal [PMID:{pmid}]."
                    pmid_picked = pmid
                    break
            per_variant_pick[v["variant"]] = pmid_picked

        if len(selected_pmids) < 2 and top_variants:
            v = top_variants[0]
            taken_one = per_variant_pick.get(v["variant"])
            query = self._build_query(v, keywords)
            pubs = self._query_pubmed(query)

            for it in sorted([p for p in pubs if isinstance(p, dict) and "pmid" in p], key=lambda r: str(r.get("pmid", ""))):
                if len(selected_pmids) >= 2:
                    break
                pmid = str(it.get("pmid", ""))
                if pmid and pmid not in selected_pmids and pmid != taken_one:
                    selected_pmids.append(pmid)
                    pmid_syntheses[pmid] = f"{v['gene']} {v['variant']} supported by title/abstract signal [PMID:{pmid}]."
                    break

        self.logger.log_action(
            agent="EvidenceSynthesizer",
            tool="pmid_selection",
            target="global",
            inputs={"top_variants_count": len(top_variants)},
            outputs={"selected_pmids": selected_pmids},
            latency_ms=0,
        )
        return selected_pmids, pmid_syntheses


class TrialMatcher:
    """Matches the best variant to recruiting trials."""

    def __init__(self, logger: JSONLLogger, cache_dir: str):
        self.logger = logger
        self.cache_dir = cache_dir

    def _get_status(self, tr: Dict) -> str:
        return tr.get("overall_status") or tr.get("OverallStatus") or ""

    def _phase_score(self, phase_val) -> int:
        if not phase_val:
            return 0
        t = str(phase_val).lower()
        if "phase 3" in t:
            return 3
        if "phase 2" in t:
            return 2
        if "phase 1" in t:
            return 1
        return 0

    def _query_trials(self, expr: str) -> List[Dict]:
        ct_key = _safe_cache_key(expr)
        ct_cache = os.path.join(self.cache_dir, f"ct_{ct_key}.json")

        if os.path.exists(ct_cache):
            with open(ct_cache, "r", encoding="utf-8") as fh:
                trials_list = json.load(fh)
            ncts = [str(t.get("nct_id") or t.get("NCTId") or "").strip() for t in trials_list if isinstance(t, dict)]
            self.logger.log_action(
                agent="TrialMatcher",
                tool="query_clinicaltrials",
                target=expr,
                inputs={"expr": expr},
                outputs={"ok": True, "cached": True, "n": len(trials_list), "nct_ids": ncts},
                latency_ms=0,
            )
            return trials_list if isinstance(trials_list, list) else []

        t0 = time.time()
        try:
            res = query_clinicaltrials(expr)
            latency = int((time.time() - t0) * 1000)
            trials_list = res if isinstance(res, list) else []
            with open(ct_cache, "w", encoding="utf-8") as fh:
                json.dump(trials_list, fh)
            ncts = [str(t.get("nct_id") or t.get("NCTId") or "").strip() for t in trials_list if isinstance(t, dict)]
            self.logger.log_action(
                agent="TrialMatcher",
                tool="query_clinicaltrials",
                target=expr,
                inputs={"expr": expr},
                outputs={"ok": True, "n": len(trials_list), "nct_ids": ncts},
                latency_ms=latency,
            )
            return trials_list
        except Exception as exc:  # pragma: no cover - defensive logging
            latency = int((time.time() - t0) * 1000)
            self.logger.log_action(
                agent="TrialMatcher",
                tool="query_clinicaltrials",
                target=expr,
                inputs={"expr": expr},
                outputs={"ok": False, "error": str(exc)[:120]},
                latency_ms=latency,
            )
            return []

    def match(self, top_variants: List[Dict], keywords: List[str]) -> Dict:
        trial_match = {"nct_id": "NCT_NOT_FOUND", "reason": "No top variant available"}

        if not top_variants:
            self.logger.log_action(
                agent="TrialMatcher",
                tool="select_trial",
                target="ranking",
                inputs={},
                outputs={"matched_nct": trial_match.get("nct_id")},
                latency_ms=0,
            )
            return trial_match

        best = top_variants[0]
        gene = best["gene"]
        var = best["variant"]

        gene_drugs = {
            "CFTR": ["ivacaftor", "lumacaftor", "tezacaftor", "elexacaftor"],
            "TTR": ["tafamidis", "patisiran", "inotersen"],
            "PCSK9": ["evolocumab", "alirocumab"],
            "HBB": ["voxelotor", "crizanlizumab", "hydroxyurea", "l-glutamine"],
            "GBA": ["eliglustat", "miglustat"],
            "SERPINA1": ["alpha-1 antitrypsin", "augmentation therapy"],
        }

        exprs = [f"{gene} {var}"]
        cond_hint = None
        if best["components"].get("pheno", 0) > 0:
            ct_lower = (best.get("conditions_text") or "").lower()
            for kw in keywords:
                if kw.lower() in ct_lower:
                    cond_hint = kw
                    break
        if cond_hint:
            exprs.append(f"{gene} {cond_hint}")
        for d in gene_drugs.get(gene, []):
            exprs.append(f"{gene} {d}")
            if cond_hint:
                exprs.append(f"{d} {cond_hint}")

        # Log full expression list explicitly for auditability
        self.logger.log_action(
            agent="TrialMatcher",
            tool="trial_query_exprs",
            target="planning",
            inputs={"best_variant": var},
            outputs={
                "exprs_count": len(exprs),
                **{f"expr_{i+1}": e for i, e in enumerate(exprs)},
            },
            latency_ms=0,
        )

        all_trials: List[Dict] = []
        for expr in exprs:
            trials_list = self._query_trials(expr)
            all_trials.extend(trials_list)

        seen = set()
        merged = []
        for t in all_trials:
            if isinstance(t, dict):
                nct = str(t.get("nct_id") or t.get("NCTId") or "").strip()
                trial_obj = t
            else:
                nct = str(t).strip()
                trial_obj = {"nct_id": nct}
            if nct and nct not in seen:
                seen.add(nct)
                merged.append(trial_obj)

        filt = [t for t in merged if self._get_status(t).lower().strip() in ("recruiting", "enrolling by invitation")]

        def _text_fit(trow: Dict) -> int:
            title = (trow.get("official_title") or trow.get("OfficialTitle") or "").lower()
            conds = " ; ".join(trow.get("conditions") or trow.get("Conditions") or []).lower()
            score = 0
            if gene and (gene.lower() in title or gene.lower() in conds):
                score += 1
            if cond_hint and (cond_hint.lower() in title or cond_hint.lower() in conds):
                score += 1
            return score

        def _elig_bonus(trow: Dict) -> int:
            elig = (trow.get("eligibility") or trow.get("EligibilityCriteria") or "")
            if not isinstance(elig, str):
                return 0
            el = elig.lower()
            bonus = 0
            if cond_hint and cond_hint.lower() in el:
                bonus += 1
            return bonus

        ranked = sorted(
            filt,
            key=lambda t: (
                -(1 if (t.get("study_type") or t.get("StudyType") or "").lower() == "interventional" else 0),
                -self._phase_score(t.get("phase") or t.get("Phase")),
                -(_text_fit(t) + _elig_bonus(t)),
                str(t.get("nct_id") or t.get("NCTId") or ""),
            ),
        )

        if ranked:
            pick = ranked[0]
            trial_match = {
                "nct_id": str(pick.get("nct_id") or pick.get("NCTId") or ""),
                "title": pick.get("official_title") or pick.get("OfficialTitle") or "",
                "status": self._get_status(pick),
                "reason": f"Drug-aware query, interventional preference, phase, text fit, and simple eligibility match for {gene}",
            }
        else:
            trial_match = {"nct_id": "NCT_NOT_FOUND", "reason": f"None qualifying for {exprs}"}

        self.logger.log_action(
            agent="TrialMatcher",
            tool="select_trial",
            target="ranking",
            inputs={
                "exprs_count": len(exprs),
                **{f"expr_{i+1}": e for i, e in enumerate(exprs)},
            },
            outputs={"matched_nct": trial_match.get("nct_id")},
            latency_ms=0,
        )
        return trial_match


class Orchestrator:
    """Coordinates the three-agent workflow."""

    def __init__(self, logger: JSONLLogger, seed: int):
        self.logger = logger
        self.seed = seed

    def _load_variants(self, variants_path: str) -> List[Dict]:
        variants_rows = []
        with open(variants_path, newline="", encoding="utf-8") as f:
            reader = csv.DictReader(f)
            for row in reader:
                variants_rows.append(
                    {
                        "gene": (row.get("gene") or "").strip(),
                        "variant": (row.get("variant") or "").strip(),
                        "zygosity": (row.get("zygosity") or "").strip(),
                        "notes": (row.get("notes") or "").strip(),
                    }
                )
        return variants_rows

    def _load_keywords(self, phenotypes_path: str) -> List[str]:
        return [ln.strip() for ln in open(phenotypes_path, encoding="utf-8") if ln.strip()]

    def run_workflow(self, variants_path: str, phenotypes_path: str, run_dir: str) -> None:
        run_id = os.path.basename(run_dir)

        variants_rows = self._load_variants(variants_path)
        keywords = self._load_keywords(phenotypes_path)
        self.logger.log_orchestrator_start(
            run_id, {"variants": len(variants_rows), "phenotypes": len(keywords)}
        )

        cache_dir = os.path.join(run_dir, "cache")
        os.makedirs(cache_dir, exist_ok=True)

        prioritizer = VariantPrioritizer(self.logger, cache_dir)
        synthesizer = EvidenceSynthesizer(self.logger, cache_dir)
        matcher = TrialMatcher(self.logger, cache_dir)

        top_variants = prioritizer.prioritize(variants_rows, keywords)
        selected_pmids, pmid_syntheses = synthesizer.synthesize(top_variants, keywords)
        trial_match = matcher.match(top_variants, keywords)

        report.write_artifacts(
            run_dir=run_dir,
            run_id=run_id,
            seed=self.seed,
            top_variants=top_variants,
            selected_pmids=selected_pmids,
            pmid_syntheses=pmid_syntheses,
            trial_match=trial_match,
        )

        self.logger.log_orchestrator_finish(run_id, "completed")
        print(f"SUCCESS: Artifacts written to {run_dir}")


def main() -> None:
    """Main CLI entrypoint for Orphan Finder."""
    parser = argparse.ArgumentParser(description="Orphan Finder - Variant to therapy pipeline.")
    parser.add_argument("--variants", default="variants.csv", help="Path to variants CSV file")
    parser.add_argument("--phenotypes", default="phenotype_keywords.txt", help="Path to phenotype keywords text file")
    parser.add_argument("--outdir", default="runs", help="Output directory for run results")
    parser.add_argument("--seed", type=int, default=42, help="Random seed for reproducibility")
    args = parser.parse_args()

    run_timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    run_id = f"{run_timestamp}_{random.randint(1000, 9999)}"
    run_dir = os.path.join(args.outdir, run_id)
    os.makedirs(run_dir, exist_ok=True)

    print(f"Starting run {run_id}")
    print(f"Output will be saved to: {run_dir}")

    log_filepath = os.path.join(run_dir, "run.jsonl")
    logger = JSONLLogger(log_filepath, seed=args.seed)

    orchestrator = Orchestrator(logger=logger, seed=args.seed)
    orchestrator.run_workflow(
        variants_path=args.variants,
        phenotypes_path=args.phenotypes,
        run_dir=run_dir,
    )


if __name__ == "__main__":
    main()
