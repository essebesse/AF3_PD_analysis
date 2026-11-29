"""
AlphaJudge interface scores (KosinskiLab/AlphaJudge, MIT licence).

Not named alphajudge.py: core/ is on sys.path when a script in it runs
(run_analysis_cli.py), and that name would hide the installed package.

AlphaJudge scores every interface of a model with confidence metrics and
interface biophysics (H-bonds, salt bridges, shape complementarity, buried
area, solvation energy). Its ``interface_meta_score`` is the mean of 11 of
these metrics, each as a percentile against real interfaces from its
benchmark set; it includes iptm and the AF ranking score, so it is not
independent of them.

AlphaJudge is optional (``pip install alphajudge``). It is run per prediction
from ``analyze_prediction_all_models(run_alphajudge=True)`` for every input
format of the app (AF2 / AlphaPulldown models need a PAE matrix). Results are kept in
``alphajudge_metrics.json`` in the prediction folder and reused when they
cover the requested models with the same settings. An ``interfaces.csv`` from
an earlier AlphaJudge run of your own is reused too when it covers the models.
"""

import csv
import json
import logging
import math
import re
from pathlib import Path
from typing import Dict, List, Optional

# AlphaJudge CLI defaults; its meta score percentiles were calibrated with them
CONTACT_THRESH = 8.0
PAE_FILTER = 100.0
IPSAE_PAE_CUTOFF = 10.0

RESULT_FILE = "alphajudge_metrics.json"
# Bumped when saved results must not be reused (2: models that failed to load
# are no longer saved as done)
_RESULT_FORMAT = 2
_TMP_CSV = "_alphajudge_tmp.csv"
_TEXT_FIELDS = {"jobs", "model_used", "interface", "interface_contact_prob_source"}


def alphajudge_version() -> Optional[str]:
    """Installed AlphaJudge version, or None when it is not installed."""
    try:
        from importlib.metadata import version
        return version("alphajudge")
    except Exception:
        return None


def alphajudge_available() -> bool:
    return alphajudge_version() is not None


def _settings() -> Dict:
    return {"contact_thresh": CONTACT_THRESH, "pae_filter": PAE_FILTER,
            "ipsae_pae_cutoff": IPSAE_PAE_CUTOFF}


def _clean_value(key: str, value):
    """CSV text -> number (None for empty/NaN); text columns stay text."""
    if key in _TEXT_FIELDS or value is None:
        return value
    if isinstance(value, (int, float)):
        return None if isinstance(value, float) and not math.isfinite(value) else value
    s = str(value).strip()
    if s == "":
        return None
    try:
        return int(s)
    except ValueError:
        pass
    try:
        f = float(s)
    except ValueError:
        return s
    return f if math.isfinite(f) else None


def _read_rows(csv_path: Path) -> List[Dict]:
    with open(csv_path, newline="") as f:
        return [{k: _clean_value(k, v) for k, v in row.items()} for row in csv.DictReader(f)]


def model_name(seed, sample) -> str:
    """AlphaJudge's model label for an AF3 seed/sample model."""
    return f"seed-{seed}_sample-{sample}"


def run_alphajudge(pred_dir: Path, models: List[str], fmt: str = "af3") -> Dict:
    """AlphaJudge rows for the given models of one prediction.

    fmt: the app's format of the prediction: 'af3' (local pipeline),
    'server_flat' (AF3 Server, see _server_view()), 'af2' or 'alphapulldown'
    (see _af2_view()).

    models: AlphaJudge model labels (model_label(): ``seed-N_sample-M``, or the
    AF2 model name) that are needed; the first one must be the top-ranked
    model when only that one is needed.
    Returns ``{'rows': [...], 'error': str or None, 'model_errors': {model: str}}``.
    A model without any interface (no inter-chain contact within 8 Å) has no
    rows and no error; a model AlphaJudge could not load has an entry in
    ``model_errors`` and is not saved as done, so the next run retries it.
    """
    pred_dir = Path(pred_dir)
    version = alphajudge_version()
    if version is None:
        return {"rows": [], "error": "AlphaJudge is not installed (pip install alphajudge)",
                "model_errors": {}}

    # 1. Our earlier result, same version and settings, covering these models
    result_path = pred_dir / RESULT_FILE
    if result_path.exists():
        try:
            with open(result_path) as f:
                saved = json.load(f)
            if (saved.get("result_format") == _RESULT_FORMAT
                    and saved.get("alphajudge_version") == version
                    and saved.get("settings") == _settings()
                    and set(models) <= set(saved.get("models") or [])):
                return {"rows": [r for r in saved.get("rows", []) if r.get("model_used") in models],
                        "error": None, "model_errors": {}}
        except Exception:
            pass

    # 2. interfaces.csv from a separate AlphaJudge run, if it has every model
    own_csv = pred_dir / "interfaces.csv"
    if own_csv.exists():
        try:
            rows = _read_rows(own_csv)
            # interface_sc is missing when it was run with --skip_biophysical_scores,
            # and then the meta score averages fewer than 11 metrics
            if (rows and "interface_meta_score" in rows[0] and "interface_sc" in rows[0]
                    and set(models) <= {r.get("model_used") for r in rows}):
                return {"rows": [r for r in rows if r.get("model_used") in models],
                        "error": None, "model_errors": {}}
        except Exception:
            pass

    # 3. Run AlphaJudge
    import shutil
    run_dir, view_root, missing_pae = pred_dir, None, set()
    errors = _ModelErrorLog()
    runner_log = logging.getLogger("alphajudge.runner")
    try:
        from alphajudge.runner import process
        logging.getLogger("alphajudge").setLevel(logging.WARNING)
        runner_log.addHandler(errors)
        if fmt == "server_flat":
            view_root = _server_view(pred_dir)
        elif fmt in ("af2", "alphapulldown"):
            view_root, missing_pae = _af2_view(pred_dir)
        else:
            view_root = _prefixed_view(pred_dir)
        if view_root is not None:
            run_dir = view_root / pred_dir.name
        all_models = len(models) > 1
        out = process(str(run_dir), CONTACT_THRESH, PAE_FILTER,
                      "all" if all_models else "best", IPSAE_PAE_CUTOFF,
                      per_run_csv_name=_TMP_CSV, skip_pae_png=True)
        tmp = Path(out) if out else run_dir / _TMP_CSV
        rows = _read_rows(tmp) if tmp.exists() and tmp.stat().st_size > 0 else []
        try:
            tmp.unlink()
        except OSError:
            pass
    except Exception as e:
        return {"rows": [], "error": f"AlphaJudge failed: {e}", "model_errors": {}}
    finally:
        runner_log.removeHandler(errors)
        if view_root is not None:
            shutil.rmtree(view_root, ignore_errors=True)   # links only, not the data

    model_errors = {m: errors.by_model[m] for m in models if m in errors.by_model}
    for m in models:
        if m in missing_pae:
            model_errors[m] = ("No PAE matrix for this AF2 model (needs ranked_N_PAE.csv or "
                               f"pae_{m}.json); AlphaJudge needs PAE")
    # Models that failed to load are not saved as done
    done = sorted(({r.get("model_used") for r in rows} | set(models)) - set(model_errors))
    if done:
        try:
            with open(result_path, "w") as f:
                json.dump({"result_format": _RESULT_FORMAT, "alphajudge_version": version,
                           "settings": _settings(), "models": done,
                           "rows": [r for r in rows if r.get("model_used") in done]}, f)
        except OSError:
            pass   # read-only folder: results still go into the analysis cache
    return {"rows": [r for r in rows if r.get("model_used") in models], "error": None,
            "model_errors": model_errors}


class _ModelErrorLog(logging.Handler):
    """Collects AlphaJudge's 'error processing model <m>: <reason>' messages."""

    def __init__(self):
        super().__init__(level=logging.ERROR)
        self.by_model: Dict[str, str] = {}

    def emit(self, record):
        msg = record.getMessage()
        m = re.match(r"error processing model (\S+): (.*)", msg)
        if m:
            self.by_model[m.group(1)] = f"AlphaJudge could not read model {m.group(1)}: {m.group(2)}"


def _prefixed_view(pred_dir: Path) -> Optional[Path]:
    """Temporary folder that AlphaJudge can read when pred_dir has no prefix.

    AlphaJudge takes the job prefix (to find ``<job>_model.cif`` etc.) from
    ``<job>_ranking_scores.csv``. With a plain ``ranking_scores.csv`` (older
    AF3 output, our example data) it finds no top-level model. The view holds
    links to every entry of pred_dir plus ``<job>_ranking_scores.csv``.
    Returns its root (the run folder is root/<pred_dir.name>), or None when
    no view is needed.
    """
    import os
    import tempfile
    if any(pred_dir.glob("*_ranking_scores.csv")) or not (pred_dir / "ranking_scores.csv").exists():
        return None
    from core.scanner import prediction_file_prefix
    prefix = prediction_file_prefix(pred_dir)
    if not prefix:
        return None
    root = Path(tempfile.mkdtemp(prefix="alphajudge_"))
    try:
        view = root / pred_dir.name
        view.mkdir()
        for entry in pred_dir.iterdir():
            # Not the plain ranking_scores.csv: AlphaJudge prefers it and
            # would again find no prefix
            if entry.name != "ranking_scores.csv":
                os.symlink(entry.resolve(), view / entry.name)
        os.symlink((pred_dir / "ranking_scores.csv").resolve(),
                   view / f"{prefix}_ranking_scores.csv")
    except Exception:
        # e.g. Windows without symlink permission
        import shutil
        shutil.rmtree(root, ignore_errors=True)
        raise
    return root


def _server_view(pred_dir: Path) -> Path:
    """Temporary AF3-local-shaped folder for an AF3 Server prediction.

    AlphaJudge reads AF3 local output only (``<job>_ranking_scores.csv`` and
    ``seed-N_sample-M/`` folders). AF3 Server files map one to one:
    ``<job>_model_N.cif`` -> ``model.cif``, ``<job>_full_data_N.json`` (same
    content as confidences.json) -> ``confidences.json``,
    ``<job>_summary_confidences_N.json`` -> ``summary_confidences.json``, in
    ``seed-0_sample-N/`` (the seed/sample our server records carry). The
    ranking file is written from the summaries. Returns the view root (the run
    folder is root/<pred_dir.name>).
    """
    import csv as _csv
    import os
    import shutil
    import tempfile
    models = {}
    for f in pred_dir.glob("*_summary_confidences_*.json"):
        m = re.match(r"^(.+)_summary_confidences_(\d+)\.json$", f.name)
        if m:
            models[int(m.group(2))] = m.group(1)
    if not models:
        raise ValueError(f"no AF3 Server summary_confidences files in {pred_dir}")
    prefix = models[min(models)]
    root = Path(tempfile.mkdtemp(prefix="alphajudge_"))
    try:
        view = root / pred_dir.name
        view.mkdir()
        rows = []
        for idx in sorted(models):
            files = {"model.cif": pred_dir / f"{prefix}_model_{idx}.cif",
                     "confidences.json": pred_dir / f"{prefix}_full_data_{idx}.json",
                     "summary_confidences.json": pred_dir / f"{prefix}_summary_confidences_{idx}.json"}
            if not all(f.exists() for f in files.values()):
                continue
            model_dir = view / model_name(0, idx)
            model_dir.mkdir()
            for name, src in files.items():
                os.symlink(src.resolve(), model_dir / name)
            with open(files["summary_confidences.json"]) as f:
                score = json.load(f).get("ranking_score")
            rows.append({"seed": 0, "sample": idx, "ranking_score": score})
        with open(view / f"{prefix}_ranking_scores.csv", "w", newline="") as f:
            w = _csv.DictWriter(f, fieldnames=["seed", "sample", "ranking_score"])
            w.writeheader()
            w.writerows(rows)
    except Exception:
        shutil.rmtree(root, ignore_errors=True)
        raise
    return root


def _af2_view(pred_dir: Path):
    """Temporary folder in the layout AlphaJudge's AF2 parser reads.

    AlphaJudge wants ``ranking_debug.json``, a structure whose name contains
    the model name (``<model>.pdb``) and ``pae_<model>.json``. Our AF2 folders
    (also in ``seq/``) hold ``ranked_N.pdb`` (N = rank, model = order[N]) and
    ``ranked_N_PAE.csv`` or AlphaPulldown's ``pae_<model>.json``. The view
    links ranked_N.pdb as <model>.pdb, links pae_<model>.json or writes it from
    the CSV. ``result_*.pkl`` (~1 GB each) is left out, as everywhere in the
    app, so AlphaJudge has no AF2 contact probabilities and the meta score
    averages 10 of its 11 metrics. ranking_debug.json without per-model
    ``iptm`` (AlphaPulldown writes only iptm+ptm) gets iptm = ptm = iptm+ptm,
    the value the app itself uses as iPTM for AF2.
    Returns (view root, models without PAE).
    """
    import os
    import shutil
    import tempfile
    from core.af2_pae import af2_work_dir, load_af2_pae
    work = af2_work_dir(pred_dir)
    if work is None:
        raise ValueError(f"no ranking_debug.json + ranked_0.pdb in {pred_dir}")
    with open(work / "ranking_debug.json") as f:
        rd = json.load(f)
    scores = rd.get("iptm+ptm") or rd.get("iptm_ptm") or {}
    order = rd.get("order") or list(scores)
    rd_view = dict(rd, order=order)
    if scores:
        rd_view["iptm+ptm"] = scores
        if not rd_view.get("iptm"):
            rd_view["iptm"] = scores
            rd_view.setdefault("ptm", scores)

    root = Path(tempfile.mkdtemp(prefix="alphajudge_"))
    missing_pae = set()
    try:
        view = root / pred_dir.name
        view.mkdir()
        with open(view / "ranking_debug.json", "w") as f:
            json.dump(rd_view, f)
        for idx, model in enumerate(order):
            pdb = work / f"ranked_{idx}.pdb"
            if not pdb.is_file():
                continue
            os.symlink(pdb.resolve(), view / f"{model}.pdb")
            pae_json = work / f"pae_{model}.json"
            pae_csv = work / f"ranked_{idx}_PAE.csv"
            if pae_json.is_file():
                os.symlink(pae_json.resolve(), view / pae_json.name)
            elif pae_csv.is_file():
                matrix = load_af2_pae(pae_csv)
                with open(view / f"pae_{model}.json", "w") as f:
                    json.dump([{"predicted_aligned_error": matrix.tolist()}], f)
            else:
                missing_pae.add(model)
    except Exception:
        shutil.rmtree(root, ignore_errors=True)
        raise
    return root, missing_pae


# Formats AlphaJudge can score: every format of the app (AF3 Server and AF2
# through temporary views; AF2 models need a PAE matrix)
SUPPORTED_FORMATS = ("af3", "server_flat", "af2", "alphapulldown")


def model_label(record: Dict) -> str:
    """AlphaJudge's model label for one of our records: the AF2 model name
    (ranking_debug order) for AF2, seed-N_sample-M for AF3 and AF3 Server."""
    if record.get("format") in ("af2", "alphapulldown") and record.get("model_key"):
        return record["model_key"]
    return model_name(record["seed"], record["sample"])


def _iface_key(chains: str) -> frozenset:
    """'A:B' (ours) or 'A_B' (AlphaJudge) -> {A, B}."""
    return frozenset(chains.replace(":", "_").split("_"))


def attach_alphajudge(records: List[Dict], pred_dir: Path) -> None:
    """Run AlphaJudge for the records of one prediction and store its scores.

    Sets on each record ``alphajudge`` (all AlphaJudge rows of that model, one
    per interface), ``interface_meta_score`` (of the summary pair) and
    ``alphajudge_error``; on each pair entry ``interface_meta_score``.
    AF2 / AlphaPulldown models without a PAE matrix get ``alphajudge_error``.
    """
    supported = [r for r in records if r.get("format") in SUPPORTED_FORMATS]
    for r in records:
        if r.get("format") not in SUPPORTED_FORMATS:
            r["alphajudge_error"] = f"AlphaJudge does not support format {r.get('format')!r}"
    if not supported:
        return

    # Top-ranked model first, so 'best' mode is used when only it is needed
    supported_sorted = sorted(supported, key=lambda r: not r.get("is_top_ranked"))
    wanted = [model_label(r) for r in supported_sorted]
    result = run_alphajudge(pred_dir, wanted, supported[0].get("format", "af3"))

    by_model: Dict[str, List[Dict]] = {}
    for row in result["rows"]:
        by_model.setdefault(row.get("model_used"), []).append(row)

    for r in supported:
        rows = by_model.get(model_label(r), [])
        r["alphajudge"] = rows
        r["alphajudge_error"] = (result["error"]
                                 or result.get("model_errors", {}).get(model_label(r)))
        score_by_iface = {_iface_key(row["interface"]): row.get("interface_meta_score")
                          for row in rows if row.get("interface")}
        for p in r.get("pairs") or []:
            if p.get("chains"):
                p["interface_meta_score"] = score_by_iface.get(_iface_key(p["chains"]))
        r["interface_meta_score"] = (score_by_iface.get(_iface_key(r["chain_pair"]))
                                     if r.get("chain_pair") else None)
        if r.get("chain_pair") is None and len(rows) == 1:
            # Old two-chain records without chain_pair
            r["interface_meta_score"] = rows[0].get("interface_meta_score")


def has_alphajudge(record: Dict) -> bool:
    """True when AlphaJudge was run for this record (rows may be empty)."""
    return "alphajudge" in record
