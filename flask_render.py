from flask import Flask, request, render_template, jsonify, redirect, url_for
import pandas as pd
import uuid
import threading
import concurrent.futures
import time
import os
import logging
from flask_limiter import Limiter
from flask_limiter.util import get_remote_address

# Logging level comes from the LOG_LEVEL environment variable and defaults to WARNING.
logging.basicConfig(
    level=os.environ.get("LOG_LEVEL", "WARNING").upper(),
    format="%(asctime)s %(levelname)s %(name)s: %(message)s",
)
logger = logging.getLogger("feta")
from datetime import datetime, timezone
from math import isnan, isinf
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests


app = Flask(__name__)

# Per-IP rate limits on the compute-heavy routes, so a loop of requests cannot monopolize the
# worker pool.
limiter = Limiter(key_func=get_remote_address, app=app, default_limits=[])


# Every /api/v1 failure is an RFC 9457 problem document (application/problem+json), and every
# /api response carries CORS headers.
def _api_error(status, type_suffix, title, detail, **extra):
    """Build a Flask response for an /api/v1 failure, shaped as an RFC 9457 problem
    document. `type_suffix` becomes the machine-readable `type` URI a client can branch on,
    and extra keyword arguments are merged into the document.
    """
    body = {
        "type": request.url_root.rstrip("/") + "/api/v1/problems/" + type_suffix,
        "title": title,
        "status": status,
        "detail": detail,
        "instance": request.path,
        "request_id": uuid.uuid4().hex[:16],
    }
    body.update(extra)
    resp = jsonify(body)
    resp.status_code = status
    resp.headers["Content-Type"] = "application/problem+json; charset=utf-8"
    resp.headers["Cache-Control"] = "no-store"
    return resp


@app.after_request
def _add_api_cors_headers(response):
    """Scope CORS headers to the /api/* surface only; the rest of the site is same-origin
    browser traffic.
    """
    if request.path.startswith("/api/"):
        response.headers["Access-Control-Allow-Origin"] = "*"
        existing_vary = response.headers.get("Vary", "")
        vary_parts = [v.strip() for v in existing_vary.split(",") if v.strip()]
        for needed in ("Accept", "Accept-Encoding", "Origin"):
            if needed not in vary_parts:
                vary_parts.append(needed)
        response.headers["Vary"] = ", ".join(vary_parts)
    return response

# All per-genotype annotation files live flat in one directory under a single
# "{genotype}_<ontology>.tsv" naming convention.
ANNOTATIONS_DIR = "data/annotations"

# Ontology key -> filename-suffix templates. B73 has coverage for all 16 keys; non-B73 NAM
# genotypes have only the 9-key subset in NON_B73_ONTOLOGY_KEYS.
ONTOLOGY_TEMPLATES = {
    "gomap":          "{genotype}_gomap_go.tsv",
    "entapgo":        "{genotype}_entap_go.tsv",
    "pannzergo":      "{genotype}_pannzer_go.tsv",
    "entapkegg":      "{genotype}_entap_kegg.tsv",
    "metacyc":        "{genotype}_corncyc.tsv",
    "reactome":       "{genotype}_reactome.tsv",
    "e2p2pathways":   "{genotype}_e2p2_pathways.tsv",
    "pannzerec":      "{genotype}_pannzer_enzyme_commission.tsv",
    "e2p2ec":         "{genotype}_e2p2_enzyme_commission.tsv",
    "pfam":           "{genotype}_pfam.tsv",
    "scatac":         "{genotype}_scatac.tsv",
    "gene_family":    "{genotype}_loci.tsv",
    "wallace_traits": "{genotype}_wallace_traits.tsv",
    "atlas_traits":   "{genotype}_atlas_traits.tsv",
    "deeploc":        "{genotype}_deeploc.tsv",
    "interproscan":   "{genotype}_interproscan.tsv",
}

def ontology_file_for(genotype, ontology_key):
    """Resolve the annotation file path for a given genotype + ontology key,
    or None if that ontology key has no template."""
    template = ONTOLOGY_TEMPLATES.get(ontology_key)
    if not template:
        return None
    return f"{ANNOTATIONS_DIR}/{template.format(genotype=genotype)}"

NON_B73_GENOTYPES = [
    "B97","CML52","CML69","CML103","CML228","CML247","CML277",
    "CML322","CML333","HP301","Il14H","Ki3","Ki11","Ky21",
    "M37W","M162W","Mo18W","Ms71","NC350","NC358",
    "Oh7B","Oh43","P39","Tx303","Tzi8"
]
ALL_GENOTYPES = ["B73"] + NON_B73_GENOTYPES

# Ontology keys with annotation coverage for non-B73 genotypes; B73 has the full superset.
NON_B73_ONTOLOGY_KEYS = [
    "gomap", "pannzergo", "entapgo", "pannzerec", "e2p2ec", "e2p2pathways",
    "pfam", "deeploc", "interproscan"
]

def ontology_keys_for(genotype):
    """Set of ontology keys with annotation coverage for a given genotype."""
    return set(ONTOLOGY_TEMPLATES) if genotype == "B73" else set(NON_B73_ONTOLOGY_KEYS)

_GENOTYPE_PREFIXES = None

# Bounded pool caps concurrent enrichment computations; excess submissions queue instead of
# spawning more threads.
job_executor = concurrent.futures.ThreadPoolExecutor(
    max_workers=4, thread_name_prefix="enrichment-job"
)
app.config["MAX_CONTENT_LENGTH"] = 32 * 1024 * 1024  # 32 MB

jobs = {}

JOBS_TTL_SECONDS = 2 * 60 * 60  # 2 hours


def _create_job(job_id):
    """Register a new job in the `jobs` dict and sweep stale entries."""
    jobs[job_id] = {"status": "processing", "data": None, "created_at": time.time()}
    now = time.time()
    stale = [jid for jid, entry in jobs.items()
             if now - entry.get("created_at", now) > JOBS_TTL_SECONDS]
    for jid in stale:
        jobs.pop(jid, None)

# Custom uploaded backgrounds keyed by background_id; each entry is {"gene_set": [...],
# "genotype": str, "prefix": str}.
uploaded_backgrounds = {}

# Persistent, repeatedly-readable store of API job outcomes. Unlike `jobs`, entries here are not
# popped on read.
API_JOB_RESULT_TTL_SECONDS = 24 * 60 * 60  # results stay available for 24h
api_job_results = {}


def _store_api_job_result(job_id, job_type, status, data):
    """Write a job's outcome to the persistent, repeatedly-readable API store. Call this
    wherever a job in `jobs` is marked completed or failed so the two stores never
    disagree.
    """
    now = time.time()
    api_job_results[job_id] = {
        "type": job_type, "status": status, "completed_at": now, "data": data,
    }
    stale = [jid for jid, entry in api_job_results.items()
              if now - entry["completed_at"] > API_JOB_RESULT_TTL_SECONDS]
    for jid in stale:
        api_job_results.pop(jid, None)


def _get_api_job_result(job_id):
    """Read a job's outcome from the persistent store, or None if the id is
    unknown or has aged out. Never mutates/removes the entry on read.
    """
    return api_job_results.get(job_id)

def get_genotype_prefixes():
    """Load prefix→genotype mapping on first use. Returns {} if file missing."""
    global _GENOTYPE_PREFIXES
    if _GENOTYPE_PREFIXES is None:
        try:
            df = pd.read_csv("data/genotypes.txt", sep="\t")
            _GENOTYPE_PREFIXES = dict(zip(df["PREFIX"], df["GENOTYPE"]))
        except Exception as e:
            print(f"WARNING: could not load genotypes.txt: {e}")
            _GENOTYPE_PREFIXES = {}
    return _GENOTYPE_PREFIXES

def detect_genotype(gene_list):
    """Detect genotype from the prefix of the first recognisable gene ID.
    Returns (genotype, prefix) or (None, None) if unrecognised."""
    prefixes = get_genotype_prefixes()
    for gene in gene_list:
        for prefix, genotype in prefixes.items():
            if gene.startswith(prefix):
                return genotype, prefix
    return None, None

def psauron_file_for(genotype):
    """Return the PSAURON file path for a given genotype."""
    return f"{ANNOTATIONS_DIR}/{genotype}_psauron.tsv"


def phylostratr_file_for(genotype):
    """Return the Phylostratr file path for a given genotype."""
    return f"{ANNOTATIONS_DIR}/{genotype}_phylostratr.tsv"


def _finite_ratio_or_sentinel(numerator, denominator):
    """Divide numerator by denominator, returning a JSON-safe value. Non-finite results
    come back as the strings "Infinity" or "N/A" rather than float('inf')/nan, which
    JSON.parse() rejects.
    """
    if denominator == 0:
        return "Infinity" if numerator > 0 else "N/A"
    return numerator / denominator


def calculate_enrichment(gene_model_list, query_genes, background_genes):
    """Fisher's exact test and fold enrichment for a single annotation term. Everything is
    computed inside one gene universe -- the background -- so the term's gene list and the
    query are both restricted to it first.
    """
    bg = background_genes if isinstance(background_genes, (set, frozenset)) else set(background_genes)
    genes_in_pathway = set(gene_model_list) & bg
    genes_in_query   = set(query_genes) & bg
    N = len(bg)

    if not N or not genes_in_pathway or not genes_in_query:
        return None

    hits      = genes_in_pathway & genes_in_query
    n_pathway = len(genes_in_pathway)
    n_query   = len(genes_in_query)

    a = len(hits)
    b = n_pathway - a
    c = n_query - a
    d = N - n_pathway - n_query + a
    contingency_table = [[a, b], [c, d]]

    observed = a / n_query
    expected = n_pathway / N

    # A term whose observed proportion equals its expected proportion shows no deviation from
    # the null, so skip Fisher's exact test entirely.
    if a * N == n_pathway * n_query:
        return None

    expected_hits = round(expected * n_query)
    etype         = "Overenriched" if a * N > n_pathway * n_query else "Underenriched"

    odds_ratio, p_value = fisher_exact(contingency_table)

    # Ratio of observed proportion (query) to expected proportion (background); >1 means
    # over-represented.
    fold_enrichment = _finite_ratio_or_sentinel(observed, expected)

    # fisher_exact returns inf when b*c == 0 and nan in the fully degenerate case, so route it
    # through the same JSON-safe sentinel.
    if isnan(odds_ratio):
        odds_ratio_safe = "N/A"
    elif isinf(odds_ratio):
        odds_ratio_safe = "Infinity"
    else:
        odds_ratio_safe = float(odds_ratio)

    return {
        "p_value":               float(p_value),
        "type":                  etype,
        "observed":              observed,
        "expected":              expected,
        "expected_hits":         expected_hits,
        "hits":                  a,
        "genes":                 "; ".join(sorted(hits)),
        "fold_enrichment":       fold_enrichment,
        "odds_ratio":            odds_ratio_safe,
        # Sizes of the universe this row was computed in; Gene Ratio and Expected Ratio are
        # derived from exactly these.
        "query_size":            n_query,
        "background_size":       N,
    }


def run_enrichment(classification_file, query_genes, background_genes, p_value_type, p_value_cutoff,
                   background_input_size=None):
    try:
        df = pd.read_csv(classification_file, sep="\t")
    except FileNotFoundError:
        raise FileNotFoundError(f"Annotation file not found: {classification_file}")
    results = []

    # Both the term's genes and the query are restricted to the background, so the proportions
    # and the Fisher table share one universe.
    bg        = set(background_genes)
    query_all = set(query_genes)
    query     = query_all & bg
    n_dropped = len(query_all) - len(query)
    if n_dropped:
        logger.warning(
            "%d of %d query genes are not in the background and were excluded "
            "from enrichment (%s).", n_dropped, len(query_all), classification_file
        )
    if not bg or not query:
        return results

    for _, row in df.iterrows():
        gene_models = set(str(row["GENE_MODEL"]).split(";")) & bg
        if not gene_models & query:
            continue
        result = calculate_enrichment(gene_models, query, bg)
        if result is None:
            continue
        result["label"]                = str(row["LABEL"]) if pd.notna(row["LABEL"]) else ""
        result["name"]                 = str(row["NAME"])  if pd.notna(row["NAME"])  else ""
        # Term size within the background, not the genome-wide count.
        result["total_genes_in_label"] = len(gene_models)
        # Unique gene IDs submitted, before dropping those not in the background.
        result["query_input_size"]     = len(query_all)
        # Unique IDs supplied for the background before unrecognised ones are dropped; equals
        # background_size for a whole-genome background.
        result["background_input_size"] = background_input_size if background_input_size is not None else len(bg)
        results.append(result)

    if not results:
        return results

    if p_value_type == "Bonferroni":
        n = len(results)
        for r in results:
            r["adj_p_value"] = float(min(r["p_value"] * n, 1.0))
    elif p_value_type == "Benjamini-Hochberg":
        pvals     = [r["p_value"] for r in results]
        corrected = multipletests(pvals, method="fdr_bh")[1]
        for r, p_corr in zip(results, corrected):
            r["adj_p_value"] = 1.0 if isnan(p_corr) else float(p_corr)
    else:
        n = len(results)
        for r in results:
            r["adj_p_value"] = float(min(r["p_value"] * n, 1.0))

    return [r for r in results if r["adj_p_value"] <= p_value_cutoff]


@app.route("/", methods=["GET"])
def landing():
    return render_template("landing.html")


@app.route("/enrichment", methods=["GET"])
def enrichment():
    return render_template("enrichment.html")


# Legacy routes kept as redirects for stale bookmarks and external links.
@app.route("/index", methods=["GET"])
def index():
    return redirect(url_for("enrichment"), code=301)


@app.route("/nonb73", methods=["GET"])
def nonb73():
    return redirect(url_for("enrichment"), code=301)


@app.route("/rnaseq", methods=["GET"])
def rnaseq():
    return render_template("rnaseq.html")


def _generic_server_error(e, context=None):
    """Return an opaque 500 to the caller and log the real exception server-side. Keeps
    internal paths and library versions out of API responses.
    """
    import traceback
    traceback.print_exc()
    request_id = uuid.uuid4().hex[:12]
    logger.error("Unhandled error (request_id=%s)%s: %s", request_id,
                 f" [{context}]" if context else "", e)
    message = f"Server error (request_id: {request_id})."
    if context:
        message = f"Server error {context} (request_id: {request_id})."
    return jsonify({"error": message, "request_id": request_id}), 500


@app.route("/rnaseq_studies", methods=["GET"])
def rnaseq_studies():
    import os, csv
    studies_file = "data/rnaseq_studies.txt"
    try:
        studies = []
        try:
            fh = open(studies_file, newline="", encoding="utf-8")
        except UnicodeDecodeError:
            fh = open(studies_file, newline="", encoding="latin-1")
        with fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                studies.append({
                    "filename":     row.get("Filename",     "").strip(),
                    "display_name": row.get("Display Name", "").strip(),
                    "genotype":     row.get("Genotype",     "").strip(),
                    "curation":     row.get("Curation Set", "").strip(),
                    "tissue":       row.get("Tissue",       "").strip(),
                    "condition":    row.get("Condition",    "").strip(),
                })
        return jsonify({"studies": studies})
    except FileNotFoundError:
        return jsonify({"error": f"rnaseq_studies.txt not found at {studies_file}"}), 404
    except Exception as e:
        return _generic_server_error(e, context="loading the study list")


@app.route("/rnaseq_filepath/<path:filename>", methods=["GET"])
def rnaseq_filepath(filename):
    import os
    safe = os.path.basename(filename)
    filepath = os.path.join("data/rnaseq", safe)
    print(f"Looking for file at: {os.path.abspath(filepath)}")
    if not os.path.isfile(filepath):
        return jsonify({"error": f"File not found: {safe}"}), 404
    try:
        with open(filepath, encoding="utf-8") as f:
            content = f.read()
    except UnicodeDecodeError:
        with open(filepath, encoding="latin-1") as f:
            content = f.read()
    return content, 200, {"Content-Type": "text/plain; charset=utf-8"}


@app.route("/analytics", methods=["GET"])
def analytics():
    return render_template("analytics.html")

@app.route("/faq", methods=["GET"])
def faq():
    return render_template("faq.html")

@app.route("/api", methods=["GET"])
def api_docs():
    return render_template("api.html")


@app.route("/data-sources", methods=["GET"])
def data_sources():
    return render_template("data_sources.html")


@app.route("/detect_genotype", methods=["POST"])
@limiter.limit("30 per minute")
def detect_genotype_route():
    try:
        genes_text  = request.form.get("genes", "").strip()
        gene_list   = [g.strip().replace("\r", "") for g in genes_text.split("\n") if g.strip()]
        if not gene_list:
            return jsonify({"error": "No genes provided."}), 400
        genotype, prefix = detect_genotype(gene_list)
        if genotype is None:
            return jsonify({"error": "Could not detect genotype. Please verify your gene model IDs."}), 400
        return jsonify({"genotype": genotype, "prefix": prefix})
    except Exception as e:
        return _generic_server_error(e, context="detecting the genotype")


def _process_background_upload(file_storage):
    """Core background-upload computation, independent of how the request arrived. Takes a
    Werkzeug FileStorage and returns the background_id, detected genotype and gene counts.
    """
    import re

    if file_storage is None or not file_storage.filename:
        raise _ApiInputError(400, "No file provided.")

    try:
        raw = file_storage.read().decode("utf-8", errors="replace")
    except Exception as e:
        raise _ApiInputError(400, f"Could not read uploaded file: {str(e)}")

    # Robust to newline-, comma- or tab-delimited lists. A stray header token is harmless
    # because detect_genotype only needs one matching ID.
    tokens = [t.strip().replace("\r", "") for t in re.split(r"[\n,\t]+", raw) if t.strip()]
    gene_set = sorted(set(tokens))

    if not gene_set:
        raise _ApiInputError(400, "The uploaded file contained no gene models.")

    genotype, prefix = detect_genotype(gene_set)
    if genotype is None:
        raise _ApiInputError(400, "Background could not be loaded. Please verify the gene model identifiers and resubmit.")

    # The enrichment background must contain only real gene models, and the caller needs the
    # count of uploaded IDs actually recognised.
    gene_model_file = f"{ANNOTATIONS_DIR}/{genotype}.tsv"
    try:
        gm_df = pd.read_csv(gene_model_file, sep="\t")
        known_genes = set(gm_df["GENE_MODEL"].astype(str).values)
    except FileNotFoundError:
        raise _ApiInputError(500, f"No reference gene model file found for genotype '{genotype}'.")

    valid_genes = sorted(set(gene_set) & known_genes)
    total_genes = len(gene_set)
    loaded_genes = len(valid_genes)

    if loaded_genes == 0:
        raise _ApiInputError(400, "Background could not be loaded. Please verify the gene model identifiers and resubmit.")

    background_id = str(uuid.uuid4())
    uploaded_backgrounds[background_id] = {
        "gene_set": valid_genes,
        "total_genes": total_genes,
        "genotype": genotype,
        "prefix": prefix,
    }

    return {
        "background_id": background_id,
        "genotype": genotype,
        "total_genes": total_genes,
        "loaded_genes": loaded_genes,
    }


@app.route("/upload_background", methods=["POST"])
@limiter.limit("20 per minute")
def upload_background():
    import traceback
    try:
        upload = request.files.get("file")
        return jsonify(_process_background_upload(upload))
    except _ApiInputError as e:
        return jsonify({"error": e.message}), e.status
    except Exception as e:
        return _generic_server_error(e, context="processing the upload")


class _ApiInputError(Exception):
    """Raised by the shared PSAURON and phylostratr helpers for expected, user-facing
    problems, so the form-POST routes and the /api/v1 routes can render the same failure in
    their own format.
    """
    def __init__(self, status, message):
        super().__init__(message)
        self.status = status
        self.message = message


def _resolve_background(query_genes, background_id):
    """Shared background-resolution step for PSAURON and phylostratr. Uses a previously-
    uploaded, validated gene list when background_id is given, otherwise auto-detects the
    genotype from the query genes.
    """
    background_id = (background_id or "").strip()
    if background_id:
        entry = uploaded_backgrounds.get(background_id)
        if not entry:
            raise _ApiInputError(400, "Unknown or expired background_id. Please re-upload your background file.")
        return entry["genotype"], set(entry["gene_set"])

    genotype, prefix = detect_genotype(query_genes)
    if genotype is None:
        raise _ApiInputError(400, "Could not detect genotype from gene IDs. Please check that your gene models use a recognised NAM prefix (e.g. Zm00001eb for B73, Zm00018ab for B97).")
    return genotype, None


def _compute_psauron(query_genes, background_id):
    """Core PSAURON computation, independent of how the request arrived. Raises
    _ApiInputError for expected, user-facing problems.
    """
    import numpy as np
    from scipy.stats import mannwhitneyu, ks_2samp, chi2_contingency, gaussian_kde

    if not query_genes:
        raise _ApiInputError(400, "No genes provided.")

    genotype, background_genes = _resolve_background(query_genes, background_id)

    psauron_file = psauron_file_for(genotype)
    try:
        df = pd.read_csv(psauron_file, sep="\t")
    except FileNotFoundError:
        raise _ApiInputError(500, f"PSAURON data file not found for {genotype}: {psauron_file}")

    query_set  = set(query_genes)
    pop_df     = df[df["GENE_MODEL"].isin(background_genes)] if background_genes is not None else df.copy()
    query_df   = df[df["GENE_MODEL"].isin(query_set)]

    pop_scores    = pop_df["SCORE"].dropna().values
    query_scores  = query_df["SCORE"].dropna().values
    query_missing = int(len(query_set) - len(query_df))

    if len(query_scores) < 2:
        raise _ApiInputError(400, f"Fewer than 2 query genes found in PSAURON data for {genotype}. Please check your gene IDs.")

    x_grid      = np.linspace(0, 1, 300)
    pop_kde_y   = gaussian_kde(pop_scores,   bw_method="silverman")(x_grid).tolist()
    query_kde_y = gaussian_kde(query_scores, bw_method="silverman")(x_grid).tolist()

    pop_true_n   = int(pop_df["NAME"].astype(bool).sum())
    query_true_n = int(query_df["NAME"].astype(bool).sum())

    mw_stat, mw_p = mannwhitneyu(query_scores, pop_scores, alternative="two-sided")
    ks_stat, ks_p = ks_2samp(query_scores, pop_scores)

    q_true  = query_true_n
    q_false = int(len(query_scores)) - q_true
    p_true  = pop_true_n
    p_false = int(len(pop_scores)) - p_true
    contingency = [[q_true, q_false], [p_true - q_true, p_false - q_false]]
    try:
        _, chi2_p, _, _ = chi2_contingency(contingency)
    except Exception:
        chi2_p = 1.0

    return {
        "genotype":      genotype,
        "x_grid":        x_grid.tolist(),
        "pop_kde_y":     pop_kde_y,
        "query_kde_y":   query_kde_y,
        "pop_n":         int(len(pop_scores)),
        "query_n":       int(len(query_scores)),
        "query_missing": query_missing,
        "stats": {
            "query_mean":     float(np.mean(query_scores)),
            "pop_mean":       float(np.mean(pop_scores)),
            "query_median":   float(np.median(query_scores)),
            "pop_median":     float(np.median(pop_scores)),
            "query_true_pct": q_true / len(query_scores) if len(query_scores) else 0,
            "pop_true_pct":   p_true / len(pop_scores)   if len(pop_scores)   else 0,
            "mw_pvalue":      float(mw_p),
            "ks_pvalue":      float(ks_p),
            "chi2_pvalue":    float(chi2_p),
        }
    }


@app.route("/psauron", methods=["POST"])
@limiter.limit("20 per minute")
def psauron():
    import traceback
    try:
        genes_text  = request.form.get("genes", "").strip()
        query_genes = [g.strip().replace("\r", "") for g in genes_text.split("\n") if g.strip()]
        background_id = request.form.get("background_id", "").strip()
        return jsonify(_compute_psauron(query_genes, background_id))
    except _ApiInputError as e:
        return jsonify({"error": e.message}), e.status
    except Exception as e:
        return _generic_server_error(e, context="running PSAURON")


def _compute_phylostratr(query_genes, background_id):
    """Core phylostratr computation, independent of how the request arrived. Raises
    _ApiInputError for expected, user-facing problems.
    """
    from scipy.stats import chi2_contingency, fisher_exact
    from statsmodels.stats.multitest import multipletests

    if not query_genes:
        raise _ApiInputError(400, "No genes provided.")

    genotype, background_genes = _resolve_background(query_genes, background_id)

    phyfile = phylostratr_file_for(genotype)
    try:
        df = pd.read_csv(phyfile, sep="\t")
    except FileNotFoundError:
        raise _ApiInputError(500, f"Phylostratr file not found for {genotype}: {phyfile}")

    df = df.dropna(subset=["LABEL"])
    df["LABEL"] = df["LABEL"].astype(float)

    query_set = set(query_genes)
    query_df  = df[df["GENE_MODEL"].isin(query_set)]
    pop_df    = df[df["GENE_MODEL"].isin(background_genes)] if background_genes is not None else df

    strata = (pop_df[["LABEL", "NAME"]]
              .drop_duplicates()
              .sort_values("LABEL")
              .values.tolist())

    pop_total     = len(pop_df)
    query_total   = len(query_df)
    query_missing = len(query_set) - query_total

    pop_counts   = pop_df.groupby("LABEL").size().to_dict()
    query_counts = query_df.groupby("LABEL").size().to_dict()

    raw_pvals = []
    strata_out = []
    for label, name in strata:
        pc = int(pop_counts.get(label, 0))
        qc = int(query_counts.get(label, 0))
        # 2x2: in-stratum vs out-of-stratum, query vs population
        table = [
            [qc,               query_total - qc],
            [pc - qc,          (pop_total - query_total) - (pc - qc)],
        ]
        try:
            _, p = fisher_exact(table)
        except Exception:
            p = 1.0
        raw_pvals.append(p)
        direction = "over" if (qc / query_total if query_total else 0) > (pc / pop_total if pop_total else 0) else "under"
        strata_out.append({
            "label":       label,
            "name":        name,
            "pop_count":   pc,
            "query_count": qc,
            "pop_pct":     round(pc / pop_total   * 100, 2) if pop_total   else 0,
            "query_pct":   round(qc / query_total * 100, 2) if query_total else 0,
            "direction":   direction,
            "raw_pvalue":  float(p),
        })

    if raw_pvals:
        adj = multipletests(raw_pvals, method="fdr_bh")[1]
        for s, ap in zip(strata_out, adj):
            s["adj_pvalue"] = float(ap)
    else:
        for s in strata_out:
            s["adj_pvalue"] = 1.0

    contingency = [
        [s["query_count"] for s in strata_out],
        [s["pop_count"]   for s in strata_out],
    ]
    try:
        _, chi2_p, _, _ = chi2_contingency(contingency)
    except Exception:
        chi2_p = 1.0

    return {
        "genotype":      genotype,
        "strata":        strata_out,
        "pop_total":     pop_total,
        "query_total":   query_total,
        "query_missing": query_missing,
        "chi2_pvalue":   float(chi2_p),
    }


@app.route("/phylostratr", methods=["POST"])
@limiter.limit("20 per minute")
def phylostratr():
    import traceback
    try:
        genes_text  = request.form.get("genes", "").strip()
        query_genes = [g.strip().replace("\r", "") for g in genes_text.split("\n") if g.strip()]
        background_id = request.form.get("background_id", "").strip()
        return jsonify(_compute_phylostratr(query_genes, background_id))
    except _ApiInputError as e:
        return jsonify({"error": e.message}), e.status
    except Exception as e:
        return _generic_server_error(e, context="running phylostratr")


@app.route("/validate_genes", methods=["POST"])
@limiter.limit("30 per minute")
def validate_genes():
    import traceback
    try:
        genes_text  = request.form.get("genes", "").strip()
        query_genes = [g.strip().replace("\r", "") for g in genes_text.split("\n") if g.strip()]
        if not query_genes:
            return jsonify({"error": "No genes provided."}), 400

        # Optional explicit background pins: a previously-uploaded custom background, or a
        # whole-genome selection. With neither, fall back to auto-detection.
        background_id = request.form.get("background_id", "").strip()
        genome        = request.form.get("genome", "").strip()

        detected_genotype, detected_prefix = detect_genotype(query_genes)

        known_genes = set()
        genotype = None

        if background_id:
            entry = uploaded_backgrounds.get(background_id)
            if not entry:
                return jsonify({"error": "Unknown or expired background_id. Please re-upload your background file."}), 400
            known_genes = set(entry["gene_set"])
            genotype = entry["genotype"]

        elif genome:
            genotype = genome
            gene_model_file = f"{ANNOTATIONS_DIR}/{genotype}.tsv"
            try:
                gm_df = pd.read_csv(gene_model_file, sep="\t")
                known_genes = set(gm_df["GENE_MODEL"].astype(str).values)
            except FileNotFoundError:
                return jsonify({"error": f"Unknown genome: '{genotype}'."}), 400

        else:
            genotype = detected_genotype

            bg_file = f"{ANNOTATIONS_DIR}/{genotype}_background.txt" if genotype else None
            if bg_file:
                try:
                    with open(bg_file) as f:
                        known_genes = {l.strip() for l in f if l.strip()}
                except FileNotFoundError:
                    pass

            if not known_genes and genotype:
                ref_file = ontology_file_for(genotype, "deeploc")
                try:
                    df = pd.read_csv(ref_file, sep="\t")
                    for row in df["GENE_MODEL"]:
                        known_genes.update(str(row).split(";"))
                except Exception:
                    pass

        # Warn when the pasted genes auto-detect as a genotype other than the one the caller
        # pinned.
        warning = None
        if genotype and detected_genotype and detected_genotype != genotype:
            warning = f"These genes look like {detected_genotype}, but validation ran against {genotype}."

        not_found = [g for g in query_genes if g not in known_genes] if known_genes else query_genes

        response = {
            "genotype": genotype,
            "detected_genotype": detected_genotype,
            "total": len(query_genes),
            "found": len(query_genes) - len(not_found),
            "not_found": not_found,
        }
        if warning:
            response["warning"] = warning

        return jsonify(response)
    except Exception as e:
        return _generic_server_error(e, context="validating genes")


@app.route("/start_query", methods=["POST"])
@limiter.limit("10 per minute")
def start_query():

    form_data = request.form.to_dict()

    job_id = str(uuid.uuid4())
    _create_job(job_id)

    job_executor.submit(run_enrichment_job, job_id, form_data)

    return jsonify({"job_id": job_id, "status": "processing"})


def _fail_job(job_id, message, job_type="enrichment"):
    """Mark a job as completed with a plain, JSON-serializable error payload. Also records
    the failure in the persistent API job-result store.
    """
    # Preserve created_at so the TTL sweep keeps tracking the job's real age across this status
    # transition.
    created_at = jobs.get(job_id, {}).get("created_at", time.time())
    jobs[job_id] = {"status": "completed", "data": {"error": message}, "created_at": created_at}
    _store_api_job_result(job_id, job_type, "failed", {"error": message})


# Ontology <select> field names the enrichment form may submit; non-B73 forms populate only a
# subset, so scanning the superset is safe.
ONTOLOGY_FORM_FIELDS = [
    "go-ontology", "pathway-ontology", "ec-ontology", "domain-ontology",
    "scatac-ontology", "genefamily-ontology", "traits-ontology", "deeploc-ontology",
]


def run_enrichment_job(job_id, form_data):
    """Run the enrichment job body, guaranteeing the job resolves to a clean failure
    instead of hanging at 'processing' forever.
    """
    try:
        _run_enrichment_job_body(job_id, form_data)
    except Exception as e:
        import traceback; traceback.print_exc()
        _fail_job(job_id, "An unexpected error occurred while running this job.")


def _run_enrichment_job_body(job_id, form_data):

    logger.debug("Enrichment job %s started", job_id)
    for key, value in form_data.items():
        if key == "genes":
            genes_preview = value.split("\n")[:3]
            logger.debug("  genes: %d chars, starts with %r", len(value), genes_preview)
        else:
            logger.debug("  %s: %s", key, value)

    genes_text  = form_data.get("genes", "").strip()
    query_genes = [g.strip().replace("\r", "") for g in genes_text.split("\n") if g.strip()]
    if not query_genes:
        return _fail_job(job_id, "No genes provided.")

    p_value_type = form_data.get("evaluation", "Bonferroni")
    try:
        p_value_cutoff = float(form_data.get("pvalue", 0.05))
    except (TypeError, ValueError):
        return _fail_job(job_id, "Invalid p-value cutoff. Please provide a numeric value.")

    background_id = form_data.get("background_id", "").strip()
    genome        = (form_data.get("genome", "").strip()
                      or form_data.get("background", "").strip())

    if background_id:
        entry = uploaded_backgrounds.get(background_id)
        if not entry:
            return _fail_job(job_id, "Unknown or expired background_id. Please re-upload your background file.")
        genotype         = entry["genotype"]
        background_genes = set(entry["gene_set"])
        background_input_size = entry.get("total_genes", len(background_genes))
    else:
        genotype = genome or "B73"
        if genotype not in ALL_GENOTYPES:
            return _fail_job(job_id, "Unknown genome. Please select a supported genotype.")
        gene_model_file = f"{ANNOTATIONS_DIR}/{genotype}.tsv"
        try:
            gene_model_df = pd.read_csv(gene_model_file, sep="\t")
        except FileNotFoundError:
            return _fail_job(job_id, "Unknown genome. Please select a supported genotype.")
        background_genes = set(gene_model_df["GENE_MODEL"].values)
        background_input_size = len(background_genes)

    supported_keys = ontology_keys_for(genotype)
    selected_ontologies = {}
    for field in ONTOLOGY_FORM_FIELDS:
        ontology_name = form_data.get(field)
        if ontology_name and ontology_name in supported_keys:
            selected_ontologies[ontology_name] = ontology_file_for(genotype, ontology_name)

    if not selected_ontologies:
        return _fail_job(job_id, "No ontologies selected.")

    all_results = {}
    for ontology_name, filepath in selected_ontologies.items():
        try:
            all_results[ontology_name] = run_enrichment(
                filepath, query_genes, background_genes, p_value_type, p_value_cutoff,
                background_input_size=background_input_size
            )
        except FileNotFoundError as e:
            return _fail_job(job_id, str(e))
        except Exception as e:
            import traceback; traceback.print_exc()
            return _fail_job(job_id, f"Error running enrichment for {ontology_name}: {str(e)}")

    created_at = jobs.get(job_id, {}).get("created_at", time.time())
    jobs[job_id] = {"status": "completed", "data": all_results, "created_at": created_at}
    _store_api_job_result(job_id, "enrichment", "completed", all_results)
    logger.debug("Job %s successfully completed computation.", job_id)


@app.route('/check_query/<job_id>', methods=['GET'])
def check_query(job_id):
    job = jobs.get(job_id, {"status": "not_found"})

    if job["status"] == "completed":
        jobs.pop(job_id, None)

    # created_at is internal bookkeeping; keep the client-facing response shape unchanged.
    return jsonify({k: v for k, v in job.items() if k != "created_at"})


# API v1 — read-only JSON access to FETA's computed results. Every response uses one envelope
# shape (api_version / meta / links / data).

def _iso_utc(epoch_seconds=None):
    """RFC 3339 / ISO-8601 UTC timestamp with a 'Z' suffix."""
    dt = datetime.fromtimestamp(epoch_seconds, tz=timezone.utc) if epoch_seconds is not None \
        else datetime.now(timezone.utc)
    return dt.strftime("%Y-%m-%dT%H:%M:%SZ")


def _api_base_url():
    return request.url_root.rstrip("/") + "/api/v1"


@app.route("/api/v1/", methods=["GET"])
@app.route("/api/v1", methods=["GET"])
def api_v1_root():
    base = _api_base_url()
    return jsonify({
        "api_version": "1.0",
        "service": "FETA API",
        "description": "Read-only access to FETA's own computed results — "
                        "enrichment jobs, PSAURON scores, and phylostratr "
                        "strata — as JSON. One request per job; submit, "
                        "then fetch the same job_id as many times as needed.",
        "documentation": request.url_root.rstrip("/") + "/api",
        "endpoints": [
            {
                "method": "POST", "path": "/api/v1/enrichment",
                "description": "Submit an enrichment job. Returns a job_id immediately; "
                                "the job runs in the background.",
            },
            {
                "method": "GET", "path": "/api/v1/jobs/{job_id}",
                "description": "Fetch an enrichment job's status and result. Re-readable: "
                                "unlike the UI's polling endpoint, this never consumes the result.",
                "example": base + "/jobs/00000000-0000-0000-0000-000000000000",
            },
            {
                "method": "GET", "path": "/api/v1/psauron",
                "description": "PSAURON score-distribution comparison for a query gene list "
                                "against a genome-wide or custom background. Synchronous.",
                "example": base + "/psauron?genes=Zm00001eb067740,Zm00001eb067750",
            },
            {
                "method": "GET", "path": "/api/v1/phylostratr",
                "description": "Phylostratr evolutionary-age strata comparison for a query "
                                "gene list against a genome-wide or custom background. Synchronous.",
                "example": base + "/phylostratr?genes=Zm00001eb067740,Zm00001eb067750",
            },
            {
                "method": "POST", "path": "/api/v1/backgrounds",
                "description": "Upload a local gene-list file (.txt/.csv/.tsv) as a custom "
                                "background. Returns a background_id to pass to the other "
                                "endpoints in place of a whole-genome comparison.",
            },
        ],
        "conventions": {
            "read_only": "GET, HEAD, POST (submit only) and OPTIONS. Nothing here can "
                          "change FETA's data.",
            "no_key": "Requests are anonymous. Responses carry Access-Control-Allow-Origin: *.",
            "errors": "Every failure is an RFC 9457 problem document, application/problem+json.",
            "job_lifetime": f"A completed or failed job's result is retrievable for "
                             f"{API_JOB_RESULT_TTL_SECONDS // 3600} hours, then expires.",
            "background_lifetime": "An uploaded background has no expiry — it lives in memory "
                                    "until the server restarts.",
        },
    })


@app.route("/api/v1/jobs/<job_id>", methods=["GET"])
def api_v1_get_job(job_id):
    if len(job_id) > 200:
        return _api_error(400, "invalid-identifier", "Identifier too long",
                           "job_id is limited to 200 characters.", identifier=job_id[:200])

    result = _get_api_job_result(job_id)
    base = _api_base_url()

    if result is not None:
        status = result["status"]  # "completed" or "failed"
        attributes = {"status": status}
        sections = {}
        if status == "failed":
            attributes["error"] = result["data"].get("error", "Unknown error")
        else:
            attributes["ontologies"] = list(result["data"].keys())
            sections = result["data"]

        return jsonify({
            "api_version": "1.0",
            "meta": {
                "request_id": uuid.uuid4().hex[:16],
                "generated": _iso_utc(),
                "job_type": result["type"],
                "completed_at": _iso_utc(result["completed_at"]),
            },
            "links": {
                "self": f"{base}/jobs/{job_id}",
                "documentation": request.url_root.rstrip("/") + "/api",
            },
            "data": {
                "type": f"{result['type']}_job",
                "id": job_id,
                "attributes": attributes,
                "sections": sections,
            },
        })

    # Not yet in the persistent store, so check whether the job is still processing in the UI's
    # `jobs` dict.
    legacy_entry = jobs.get(job_id)
    if legacy_entry is not None and legacy_entry["status"] == "processing":
        return jsonify({
            "api_version": "1.0",
            "meta": {"request_id": uuid.uuid4().hex[:16], "generated": _iso_utc()},
            "links": {"self": f"{base}/jobs/{job_id}"},
            "data": {"type": "enrichment_job", "id": job_id, "attributes": {"status": "processing"}},
        })

    return _api_error(404, "job-not-found", "Job not found",
                       "No job matches that id, or its result has expired "
                       f"({API_JOB_RESULT_TTL_SECONDS // 3600}h after completion).",
                       identifier=job_id)


@app.route("/api/v1/enrichment", methods=["POST"])
@limiter.limit("10 per minute")
def api_v1_submit_enrichment():
    """Submit an enrichment job, accepting the same form fields as the UI's /start_query.
    Returns 202 with a job_id to poll.
    """
    form_data = request.form.to_dict()
    job_id = str(uuid.uuid4())
    _create_job(job_id)

    job_executor.submit(run_enrichment_job, job_id, form_data)

    base = _api_base_url()
    resp = jsonify({
        "api_version": "1.0",
        "meta": {"request_id": uuid.uuid4().hex[:16], "generated": _iso_utc()},
        "links": {"self": f"{base}/jobs/{job_id}"},
        "data": {"type": "enrichment_job", "id": job_id, "attributes": {"status": "processing"}},
    })
    resp.status_code = 202
    return resp


@app.route("/api/v1/backgrounds", methods=["POST"])
@limiter.limit("20 per minute")
def api_v1_upload_background():
    """Upload a gene-list file (.txt/.csv/.tsv) as a multipart 'file' field, as the UI's
    background-upload step does. Returns a background_id accepted by the other /api/v1
    routes.
    """
    try:
        result = _process_background_upload(request.files.get("file"))
    except _ApiInputError as e:
        type_suffix = "invalid-input" if e.status == 400 else "processing-failed"
        return _api_error(e.status, f"background-{type_suffix}", "Background upload failed", e.message)
    except Exception as e:
        return _api_error(500, "background-processing-failed", "Background upload failed", str(e))

    base = _api_base_url()
    resp = jsonify({
        "api_version": "1.0",
        "meta": {"request_id": uuid.uuid4().hex[:16], "generated": _iso_utc()},
        "links": {"self": f"{base}/backgrounds/{result['background_id']}"},
        "data": {
            "type": "background",
            "id": result["background_id"],
            "attributes": {
                "genotype":     result["genotype"],
                "total_genes":  result["total_genes"],
                "loaded_genes": result["loaded_genes"],
            },
        },
    })
    resp.status_code = 201
    return resp


def _parse_genes_param(raw):
    """GET params cannot carry the UI's newline-separated textarea, so genes are accepted
    as a comma- or newline-separated string.
    """
    return [g.strip() for g in raw.replace(",", "\n").split("\n") if g.strip()]


@app.route("/api/v1/psauron", methods=["GET"])
@limiter.limit("20 per minute")
def api_v1_psauron():
    query_genes   = _parse_genes_param(request.args.get("genes", ""))
    background_id = request.args.get("background_id", "").strip()

    try:
        result = _compute_psauron(query_genes, background_id)
    except _ApiInputError as e:
        type_suffix = "invalid-input" if e.status == 400 else "computation-failed"
        return _api_error(e.status, f"psauron-{type_suffix}", "PSAURON request failed", e.message)
    except Exception as e:
        return _api_error(500, "psauron-computation-failed", "PSAURON computation failed", str(e))

    base = _api_base_url()
    return jsonify({
        "api_version": "1.0",
        "meta": {
            "request_id": uuid.uuid4().hex[:16],
            "generated": _iso_utc(),
            "query_gene_count": len(query_genes),
        },
        "links": {
            "self": base + "/psauron",
            "documentation": request.url_root.rstrip("/") + "/api",
        },
        "data": {
            "type": "psauron_result",
            "attributes": {
                "genotype":      result["genotype"],
                "pop_n":         result["pop_n"],
                "query_n":       result["query_n"],
                "query_missing": result["query_missing"],
                "stats":         result["stats"],
            },
            "sections": {
                "distribution": {
                    "x_grid":      result["x_grid"],
                    "pop_kde_y":   result["pop_kde_y"],
                    "query_kde_y": result["query_kde_y"],
                },
            },
        },
    })


@app.route("/api/v1/phylostratr", methods=["GET"])
@limiter.limit("20 per minute")
def api_v1_phylostratr():
    query_genes   = _parse_genes_param(request.args.get("genes", ""))
    background_id = request.args.get("background_id", "").strip()

    try:
        result = _compute_phylostratr(query_genes, background_id)
    except _ApiInputError as e:
        type_suffix = "invalid-input" if e.status == 400 else "computation-failed"
        return _api_error(e.status, f"phylostratr-{type_suffix}", "Phylostratr request failed", e.message)
    except Exception as e:
        return _api_error(500, "phylostratr-computation-failed", "Phylostratr computation failed", str(e))

    base = _api_base_url()
    return jsonify({
        "api_version": "1.0",
        "meta": {
            "request_id": uuid.uuid4().hex[:16],
            "generated": _iso_utc(),
            "query_gene_count": len(query_genes),
        },
        "links": {
            "self": base + "/phylostratr",
            "documentation": request.url_root.rstrip("/") + "/api",
        },
        "data": {
            "type": "phylostratr_result",
            "attributes": {
                "genotype":      result["genotype"],
                "pop_total":     result["pop_total"],
                "query_total":   result["query_total"],
                "query_missing": result["query_missing"],
                "chi2_pvalue":   result["chi2_pvalue"],
            },
            "sections": {
                "strata": result["strata"],
            },
        },
    })


if __name__ == "__main__":
    # FLASK_DEBUG and FLASK_HOST default to the safe choices (debug off, loopback only) and must
    # be set explicitly to change them.
    debug_mode = os.environ.get("FLASK_DEBUG", "0").strip().lower() in ("1", "true", "yes")
    bind_host  = os.environ.get("FLASK_HOST", "127.0.0.1").strip() or "127.0.0.1"
    bind_port  = int(os.environ.get("FLASK_PORT", "5000"))
    app.run(host=bind_host, port=bind_port, debug=debug_mode)
