# -*- coding: utf-8 -*-
"""
Web UI for Solar Flare DAT processor.
Run: python app.py  (then open http://127.0.0.1:5000)
"""

import json
import os
import re
import sys
import traceback
import uuid
from datetime import datetime
from pathlib import Path

import pandas as pd
from flask import (Flask, redirect, render_template, request,
                   send_from_directory, url_for)

# ── ensure the processor module is importable ────────────────────────────────
BASE_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE_DIR))

from solar_flare_manual_control_final import run_processing  # noqa: E402

app = Flask(__name__, template_folder="templates")
app.config["MAX_CONTENT_LENGTH"] = 200 * 1024 * 1024  # 200 MB

RUNS_DIR = BASE_DIR / "runs"
RUNS_DIR.mkdir(exist_ok=True)


# ─────────────────────────────────────────────────────────────────────────────
# Helpers
# ─────────────────────────────────────────────────────────────────────────────

def list_runs():
    runs = []
    for meta_path in sorted(RUNS_DIR.glob("*/meta.json"), reverse=True):
        try:
            with open(meta_path, encoding="utf-8") as f:
                runs.append(json.load(f))
        except Exception:
            pass
    return runs


def load_run_meta(run_id: str) -> dict:
    meta_path = RUNS_DIR / run_id / "meta.json"
    if not meta_path.exists():
        return {}
    with open(meta_path, encoding="utf-8") as f:
        return json.load(f)


def save_run_meta(run_id: str, meta: dict) -> None:
    with open(RUNS_DIR / run_id / "meta.json", "w", encoding="utf-8") as f:
        json.dump(meta, f, ensure_ascii=False, indent=2)


def detect_cuts_from_files(names):
    """Detect cut numbers from filenames like s4n.dat, s12v.dat."""
    cuts = set()
    for name in names:
        m = re.match(r"s(\d+)[nv]", name, re.IGNORECASE)
        if m:
            cuts.add(int(m.group(1)))
    return sorted(cuts)


def read_csv_safe(path: Path) -> list[dict]:
    if not path.exists():
        return []
    try:
        df = pd.read_csv(path)
        return df.fillna("").to_dict(orient="records")
    except Exception:
        return []


def clean_calib_rows(rows: list[dict]) -> list[dict]:
    """Remove n_file/v_file columns; shorten any remaining path-like values to basename."""
    drop = {"n_file", "v_file"}
    cleaned = []
    for row in rows:
        new_row = {}
        for k, v in row.items():
            if k in drop:
                continue
            # shorten any remaining full-path strings to just the filename
            if isinstance(v, str) and ("/" in v or "\\" in v) and v.strip():
                v = Path(v).name
            new_row[k] = v
        cleaned.append(new_row)
    return cleaned


# ─────────────────────────────────────────────────────────────────────────────
# Routes
# ─────────────────────────────────────────────────────────────────────────────

@app.route("/")
def index():
    runs = list_runs()
    return render_template("index.html", runs=runs)


@app.route("/upload")
def upload():
    return render_template("upload.html")


@app.route("/process", methods=["POST"])
def process():
    files = request.files.getlist("dat_files")
    run_name = request.form.get("run_name", "").strip() or None
    manual_csv = request.files.get("manual_corrections") or request.files.get("manual_csv")

    if not files or all(f.filename == "" for f in files):
        return render_template("upload.html", error="Будь ласка, виберіть .dat файли.")

    run_id = str(uuid.uuid4())[:8]
    run_dir = RUNS_DIR / run_id
    input_dir = run_dir / "input"
    output_dir = run_dir / "output"
    input_dir.mkdir(parents=True, exist_ok=True)
    output_dir.mkdir(parents=True, exist_ok=True)

    # Save uploaded files
    saved_names = []
    for f in files:
        if f.filename:
            safe = Path(f.filename).name
            f.save(input_dir / safe)
            saved_names.append(safe)

    # Save optional manual corrections CSV
    manual_path = None
    if manual_csv and manual_csv.filename:
        manual_path = input_dir / "manual_x_corrections.csv"
        manual_csv.save(manual_path)

    cuts = detect_cuts_from_files(saved_names)
    if not cuts:
        return render_template("upload.html",
                               error="Не знайдено файлів у форматі s{N}n.dat / s{N}v.dat.")

    meta = {
        "id": run_id,
        "name": run_name or f"Run {datetime.now().strftime('%Y-%m-%d %H:%M')}",
        "timestamp": datetime.now().isoformat(),
        "cuts": cuts,
        "files": saved_names,
        "status": "running",
        "error": None,
    }
    save_run_meta(run_id, meta)

    try:
        run_processing(input_dir, output_dir, cuts, manual_path)
        meta["status"] = "done"
    except Exception as exc:
        meta["status"] = "error"
        meta["error"] = traceback.format_exc()

    save_run_meta(run_id, meta)
    return redirect(url_for("run_detail", run_id=run_id))


@app.route("/run/<run_id>")
def run_detail(run_id):
    meta = load_run_meta(run_id)
    if not meta:
        return "Run not found", 404

    output_dir = RUNS_DIR / run_id / "output"

    # Summary table
    summary = read_csv_safe(output_dir / "summary_B_by_line.csv")
    origin = read_csv_safe(output_dir / "origin_B_table.csv")
    calib_summary = clean_calib_rows(read_csv_safe(output_dir / "calibration_summary.csv"))

    # Slices: check which slice dirs exist
    cuts_info = []
    for cut in meta.get("cuts", []):
        sd = output_dir / f"slice_{cut:02d}"
        cuts_info.append({
            "cut": cut,
            "has_full_plot": (sd / "calibrated_profiles_full.png").exists(),
            "has_halpha_plot": (sd / "halpha_after_calibration.png").exists(),
            "has_h2o_plot": (sd / "h2o_after_calibration.png").exists(),
        })

    log_text = ""
    log_path = output_dir / "run_log.txt"
    if log_path.exists():
        log_text = log_path.read_text(encoding="utf-8")

    return render_template("run.html",
                           meta=meta,
                           summary=summary,
                           origin=origin,
                           calib_summary=calib_summary,
                           cuts_info=cuts_info,
                           log_text=log_text)


@app.route("/run/<run_id>/slice/<int:cut>")
def slice_detail(run_id, cut):
    meta = load_run_meta(run_id)
    if not meta:
        return "Run not found", 404

    output_dir = RUNS_DIR / run_id / "output"
    slice_dir = output_dir / f"slice_{cut:02d}"

    if not slice_dir.exists():
        return f"Slice {cut} not found", 404

    line_summary = read_csv_safe(slice_dir / "line_summary.csv")
    calib_info = clean_calib_rows(read_csv_safe(slice_dir / "calibration_info.csv"))

    # Per-line bisector pair CSVs
    lines_data = []
    lines_dir = slice_dir / "DAT_lines_and_bisectors"
    if lines_dir.exists():
        for line_dir in sorted(lines_dir.iterdir()):
            if line_dir.is_dir():
                pairs_csv = list(line_dir.glob("*_bisector_pairs.csv"))
                pairs = read_csv_safe(pairs_csv[0]) if pairs_csv else []
                lines_data.append({"name": line_dir.name.replace("_", " "), "pairs": pairs})

    has_full_plot = (slice_dir / "calibrated_profiles_full.png").exists()
    has_halpha_plot = (slice_dir / "halpha_after_calibration.png").exists()
    has_h2o_plot = (slice_dir / "h2o_after_calibration.png").exists()

    return render_template("slice.html",
                           meta=meta,
                           cut=cut,
                           line_summary=line_summary,
                           calib_info=calib_info,
                           lines_data=lines_data,
                           has_full_plot=has_full_plot,
                           has_halpha_plot=has_halpha_plot,
                           has_h2o_plot=has_h2o_plot)


@app.route("/run/<run_id>/img/<path:filename>")
def run_image(run_id, filename):
    output_dir = RUNS_DIR / run_id / "output"
    return send_from_directory(str(output_dir), filename)


@app.route("/run/<run_id>/download/<path:filename>")
def run_download(run_id, filename):
    output_dir = RUNS_DIR / run_id / "output"
    return send_from_directory(str(output_dir), filename, as_attachment=True)


@app.route("/run/<run_id>/delete", methods=["POST"])
def delete_run(run_id):
    import shutil
    run_dir = RUNS_DIR / run_id
    if run_dir.exists():
        shutil.rmtree(run_dir)
    return redirect(url_for("index"))


if __name__ == "__main__":
    print("Starting Solar Flare UI at http://127.0.0.1:5001")
    app.run(debug=True, host="127.0.0.1", port=5001)
