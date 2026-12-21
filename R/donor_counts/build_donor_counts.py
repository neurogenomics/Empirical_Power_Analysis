#!/usr/bin/env python3
# =============================================================================
# Donor counts per published single-cell study (Supplementary Table, panel b).
# -----------------------------------------------------------------------------
# Measures how many donors published human single-cell and single-nucleus
# studies actually use, from four public sources, with no literature search.
# Writes two tables into Datalink/Paper_Source_Data/:
#
#   donor_counts.csv        one row per (source, stratum): n, median, quartiles
#                           and the share of studies below 10 / 20 / 50 donors.
#                           This IS panel (b) of the supplementary table.
#   donor_deposit_bias.csv  the deposition-bias measurement quoted in Methods:
#                           what share of curated studies are deposited in
#                           CELLxGENE, and how much larger those studies are.
#
# All inputs are fixed snapshots retrieved on 2026-11-18 and shipped gzipped in
# the offline reference bundle (pipeline/reference/static/donor_counts/), pinned
# in MANIFEST.sha256. Nothing here touches the network. Each snapshot is kept
# byte-for-byte as the source returned it, so a reader can confirm that nothing
# was filtered out before counting.
#
# Sources
#   cellxgene    CZ CELLxGENE Discover curation API. donor_id is a mandatory
#                curation field, so donor counts are exact rather than inferred:
#                every dataset carries its full donor_id list, unioned over the
#                datasets of a collection (one collection ~ one publication).
#   hca          Human Cell Atlas Data Portal, Azul project index. donorCount is
#                a first-class curated field on every project.
#   svensson     Svensson/Pachter Single Cell Studies Database, `Number
#                individuals` column. Counts come from the publication rather
#                than from deposited data, so this source is not restricted to
#                studies that deposit.
#   nakatsuka    Nakatsuka et al. 2025 Nat Commun, Supplementary Data 1: the
#                only published table that counts cases and controls separately.
#   hand_survey  This manuscript's own survey of 30 human brain studies, on the
#                same axis, so panels (a) and (b) can be read against each other.
#
# Usage:
#   build_donor_counts.py [--reference DIR] [--outdir DIR]
# Defaults come from $EPA_REFERENCE_DIR and Datalink/Paper_Source_Data.
# =============================================================================

import argparse
import collections
import csv
import gzip
import json
import os
import re
import statistics

SENTINELS = {"", "na", "n/a", "unknown", "pooled", "none", "nan", "not applicable"}

BRAIN_TERMS = (
    "brain", "cortex", "cerebr", "hippocamp", "neocort", "frontal", "temporal",
    "nigra", "striat", "thalam", "spinal", "prefrontal", "amygdala", "cerebell",
)

# Donor counts for the 30 studies of panel (a), transcribed from the
# supplementary table's own chunk (supptable-study-survey). The two "~75"
# entries there are the surveyed authors' approximations and are carried over
# as 75. NOTE: these counts live in two places, here and in the supplementary
# table itself. If the table is ever edited, this list must be edited to match,
# or panel (b)'s first row will stop agreeing with panel (a) above it.
HAND_SURVEY = [
    ("Soreq 2023", 4), ("Puvogel 2024", 8), ("Bostrand 2024", 12),
    ("Belchikov 2025", 12), ("Chia 2025", 20), ("Christodoulou 2023", 23),
    ("Gamache 2023", 24), ("Almeida 2024", 27), ("Martirosyan 2024", 29),
    ("DeCasien 2026", 30), ("Li 2025", 31), ("Nishioka 2026", 41),
    ("Sayed 2021", 46), ("Murphy 2023", 48), ("Mathys 2019", 48),
    ("Yu 2024", 53), ("Soelter 2024", 56), ("Barba-Reyes 2025", 63),
    ("Maitra 2023", 71), ("Johansen 2023", 75), ("Miyoshi 2024", 75),
    ("Arbabi 2025", 76), ("Clarence 2025", 97), ("Ruzicka 2024", 140),
    ("Hoffman 2024", 299), ("Green 2024", 424), ("Mathys 2024", 427),
    ("Sun 2023", 443), ("Tang 2025", 748), ("Lee 2024", 1494),
]

# (source, stratum) in the order they appear in panel (b), with the label pair
# printed in the table.
PANEL_ORDER = [
    ("hand_survey", "brain",        "This survey, panel (a)",        "human brain"),
    ("cellxgene",   "brain",        "CZ CELLxGENE Discover",         "human brain"),
    ("cellxgene",   "all",          "CZ CELLxGENE Discover",         "all human"),
    ("cellxgene",   "nucleus",      "CZ CELLxGENE Discover",         "single-nucleus"),
    ("cellxgene",   "case_control", "CZ CELLxGENE Discover",         "case-control"),
    ("hca",         "all",          "Human Cell Atlas Data Portal",  "human projects"),
    ("svensson",    "all",          "Curated literature database",   "human"),
    ("nakatsuka",   "total",        "Published meta-analysis",       "total donors"),
    ("nakatsuka",   "smaller_arm",  "Published meta-analysis",       "smaller group"),
]


def ropen(ref, name):
    """Open a reference-bundle snapshot, transparently gunzipping it."""
    gz = os.path.join(ref, name + ".gz")
    if os.path.exists(gz):
        return gzip.open(gz, "rt", encoding="utf-8", errors="replace")
    plain = os.path.join(ref, name)
    if os.path.exists(plain):
        return open(plain, "rt", encoding="utf-8", errors="replace")
    raise SystemExit("donor_counts: reference snapshot not found: %s[.gz]"
                     % os.path.join(ref, name))


def norm_doi(d):
    d = (d or "").strip().lower()
    d = re.sub(r"^(https?://)?(dx\.)?doi\.org/", "", d)
    return d.strip().rstrip(".")


# ------------------------------------------------------------------ CELLxGENE

def cellxgene(ref):
    """Donors per collection, with the strata used in panel (b).

    A dataset is counted when it is human, is primary data (so that re-
    integrated atlases do not re-count the donors of the studies they pool),
    and records a suspension type of cell or nucleus.
    """
    with ropen(ref, "cx_datasets.json") as fh:
        datasets = json.load(fh)

    donors = collections.defaultdict(set)
    tissues = collections.defaultdict(set)
    diseases = collections.defaultdict(set)
    suspension = collections.defaultdict(set)
    for ds in datasets:
        human = any(o["label"] == "Homo sapiens" for o in (ds.get("organism") or []))
        primary = True in (ds.get("is_primary_data") or [])
        susp = set(ds.get("suspension_type") or []) & {"cell", "nucleus"}
        if not (human and primary and susp):
            continue
        cid = ds["collection_id"]
        donors[cid] |= {str(v).strip() for v in (ds.get("donor_id") or [])
                        if str(v).strip().lower() not in SENTINELS}
        tissues[cid] |= {t["label"].lower() for t in (ds.get("tissue") or [])}
        diseases[cid] |= {o["label"] for o in (ds.get("disease") or [])}
        suspension[cid] |= susp
    donors = {k: v for k, v in donors.items() if v}

    out = collections.defaultdict(list)
    for cid, d in donors.items():
        n = len(d)
        out["all"].append(n)
        # Case-control: at least one donor annotated normal AND at least one
        # annotated with a disease ontology term, in the same collection.
        if "normal" in diseases[cid] and (diseases[cid] - {"normal"}):
            out["case_control"].append(n)
        if any(term in t for t in tissues[cid] for term in BRAIN_TERMS):
            out["brain"].append(n)
        # Single-nucleus: the study used snRNA-seq for at least one of its
        # datasets. Collections mixing cell and nucleus suspensions are included,
        # because they did run single-nucleus.
        if "nucleus" in suspension[cid]:
            out["nucleus"].append(n)
    return out


# ------------------------------------------------------------------------ HCA

def hca(ref):
    with ropen(ref, "hca_azul_projects.json") as fh:
        payload = json.load(fh)
    hits = payload if isinstance(payload, list) else payload.get("hits", [])
    counts = []
    for h in hits:
        blocks = h.get("donorOrganisms") or []
        species = {s for b in blocks for s in (b.get("genusSpecies") or [])}
        if "Homo sapiens" not in species:
            continue
        n = sum(b.get("donorCount") or 0 for b in blocks)
        if n:
            counts.append(n)
    return {"all": counts}


# ------------------------------------------------------------------- Svensson

def svensson_rows(ref):
    with ropen(ref, "svensson.tsv") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def svensson(ref):
    counts = []
    for rec in svensson_rows(ref):
        raw = (rec.get("Number individuals") or "").strip()
        if re.fullmatch(r"\d+", raw) and int(raw) >= 1:
            counts.append(int(raw))
    return {"all": counts}


# ------------------------------------------------------------------ Nakatsuka

def nakatsuka(ref):
    total, smaller = [], []
    with ropen(ref, "nakatsuka_arms.csv") as fh:
        for rec in csv.DictReader(fh):
            cases, controls = int(rec["cases"]), int(rec["controls"])
            total.append(cases + controls)
            smaller.append(min(cases, controls))
    return {"total": total, "smaller_arm": smaller}


# ------------------------------------------------------------- deposition bias

def deposit_bias(ref):
    """How much larger are the studies that get deposited in CELLxGENE?

    Cross-references the curated literature database against CELLxGENE by DOI.
    The database records both the journal DOI and the preprint DOI, which is
    what makes the join possible: CELLxGENE lists a collection under whichever
    of the two the depositor supplied.
    """
    with ropen(ref, "cx_collections.json") as fh:
        collections_json = json.load(fh)
    cx_dois = set()
    for c in collections_json:
        d = norm_doi(c.get("doi") or (c.get("publisher_metadata") or {}).get("doi"))
        if d:
            cx_dois.add(d)

    rows = svensson_rows(ref)
    n_total = len(rows)
    n_deposited = 0
    donors_in, donors_out = [], []
    for rec in rows:
        dois = {norm_doi(rec.get("DOI")), norm_doi(rec.get("bioRxiv DOI"))} - {""}
        deposited = bool(dois & cx_dois)
        n_deposited += deposited
        raw = (rec.get("Number individuals") or "").strip()
        if re.fullmatch(r"\d+", raw) and int(raw) >= 1:
            (donors_in if deposited else donors_out).append(int(raw))

    med_in = statistics.median(donors_in)
    med_out = statistics.median(donors_out)
    return [
        dict(key="deposit_rate_pct", value=round(100 * n_deposited / n_total, 2),
             unit="percent",
             definition="Percentage of the %d studies in the curated literature "
                        "database that appear as a CZ CELLxGENE Discover "
                        "collection, matched on either the journal DOI or the "
                        "preprint DOI" % n_total),
        dict(key="deposit_median_donors_in", value=med_in, unit="donors",
             definition="Median donors among the %d curated studies that both "
                        "report a donor count and are deposited in CELLxGENE"
                        % len(donors_in)),
        dict(key="deposit_median_donors_out", value=med_out, unit="donors",
             definition="Median donors among the %d curated studies that report "
                        "a donor count and are not deposited in CELLxGENE"
                        % len(donors_out)),
        dict(key="deposit_donor_ratio", value=round(med_in / med_out, 3),
             unit="ratio",
             definition="deposit_median_donors_in divided by "
                        "deposit_median_donors_out: how many times larger a "
                        "deposited study is than one that is not deposited"),
    ]


# ----------------------------------------------------------------- summarising

def summarise(counts):
    counts = sorted(counts)
    n = len(counts)
    if n < 4:
        raise SystemExit("donor_counts: stratum too small to summarise (n=%d)" % n)
    q1, _, q3 = statistics.quantiles(counts, n=4, method="inclusive")
    below = lambda t: round(100 * sum(1 for c in counts if c < t) / n, 1)
    return dict(n_studies=n,
                median=round(statistics.median(counts), 1),
                q1=round(q1, 1), q3=round(q3, 1),
                pct_lt10=below(10), pct_lt20=below(20), pct_lt50=below(50))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reference",
                    default=os.path.join(os.environ.get("EPA_REFERENCE_DIR", "reference"),
                                         "donor_counts"))
    ap.add_argument("--outdir",
                    default=os.path.join("Datalink", "Paper_Source_Data"))
    args = ap.parse_args()
    ref, outdir = args.reference, args.outdir
    os.makedirs(outdir, exist_ok=True)

    by_source = {"cellxgene": cellxgene(ref), "hca": hca(ref),
                 "svensson": svensson(ref), "nakatsuka": nakatsuka(ref),
                 "hand_survey": {"brain": [n for _, n in HAND_SURVEY]}}

    rows = []
    for source, stratum, source_label, stratum_label in PANEL_ORDER:
        counts = by_source[source].get(stratum)
        if not counts:
            raise SystemExit("donor_counts: no studies for %s/%s" % (source, stratum))
        rows.append(dict(source=source, stratum=stratum,
                         source_label=source_label, stratum_label=stratum_label,
                         **summarise(counts)))

    path = os.path.join(outdir, "donor_counts.csv")
    fields = ["source", "stratum", "source_label", "stratum_label", "n_studies",
              "median", "q1", "q3", "pct_lt10", "pct_lt20", "pct_lt50"]
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    print("wrote %s (%d strata)" % (path, len(rows)))

    bias = deposit_bias(ref)
    path = os.path.join(outdir, "donor_deposit_bias.csv")
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["key", "value", "unit", "definition"])
        w.writeheader()
        w.writerows(bias)
    print("wrote %s (%d values)" % (path, len(bias)))

    for r in rows:
        print("  %-30s %-15s n=%4d median=%6.1f  IQR %5.1f-%-6.1f "
              "<10 %5.1f%%  <20 %5.1f%%  <50 %5.1f%%"
              % (r["source_label"], r["stratum_label"], r["n_studies"],
                 r["median"], r["q1"], r["q3"],
                 r["pct_lt10"], r["pct_lt20"], r["pct_lt50"]))
    for b in bias:
        print("  %-24s %s %s" % (b["key"], b["value"], b["unit"]))


if __name__ == "__main__":
    main()
