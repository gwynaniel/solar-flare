# -*- coding: utf-8 -*-
"""
Web UI for Solar Flare DAT processor.
Run: python app.py  (then open http://127.0.0.1:5000)
"""

import json
import os
import re
import shutil
import sys
import traceback
import uuid
from datetime import datetime
from pathlib import Path

import pandas as pd
from flask import (Flask, redirect, render_template, request, jsonify,
                   send_from_directory, send_file, url_for)

# ── ensure the processor module is importable ────────────────────────────────
BASE_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE_DIR))

from solar_flare_manual_control_final import read_dat, run_processing  # noqa: E402
from export_utils import (EXPORT_CATEGORIES, gather_files, available_counts,
                          build_table_groups, build_plot_groups, export_to_folder, export_to_zip)
from table_labels import friendly_column_label
from spectral_lines import LINE_CATALOG, DEFAULT_MAGNETIC_LINES
from combined_plots_pdf import ensure_combined_plots_pdf, PDF_FILENAME

app = Flask(__name__, template_folder="templates")
app.jinja_env.filters["column_label"] = friendly_column_label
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


# Accepted input: s17n.dat / s17v.dat and c17n.dat / c17v.dat.
# Suffixes such as _15 are allowed when BOTH polarization files use the same suffix.
DAT_FILENAME = re.compile(r"^(?P<prefix>[sc])(?P<cut>\d+)(?P<pol>[nv])(?P<suffix>_[a-zA-Z0-9_-]+)?\.dat$", re.I)


def collect_dat_pairs(names):
    """Return (pairs_by_cut, warnings, error), without mixing different series."""
    grouped = {}
    unknown = []
    for name in names:
        match = DAT_FILENAME.fullmatch(name)
        if match is None:
            unknown.append(name)
            continue
        key = (match['prefix'].lower(), int(match['cut']), (match['suffix'] or '').lower())
        kind = match['pol'].lower()
        group = grouped.setdefault(key, {})
        if kind in group:
            return {}, [], f"Два файли для тієї самої поляризації: {group[kind]} та {name}. Залиш один."
        group[kind] = name

    if unknown:
        return {}, [], ("Нерозпізнані DAT-файли: " + ", ".join(unknown) +
                        ". Потрібні назви типу s17n.dat/s17v.dat або c17n.dat/c17v.dat "
                        "(допускається однаковий суфікс, наприклад _15).")

    pairs = {}
    warnings = []
    for (prefix, cut, suffix), group in sorted(grouped.items()):
        if 'n' not in group or 'v' not in group:
            missing = 'n' if 'n' not in group else 'v'
            warnings.append(f"Розріз {cut}: відсутній файл {prefix}{cut}{missing}{suffix}.dat; "
                            f"наявний {group.get('n') or group.get('v')} не оброблявся.")
            continue
        if cut in pairs:
            previous = pairs[cut]
            return {}, [], (f"Для розрізу {cut} є два різні набори файлів "
                            f"({previous['n']}/{previous['v']} та {group['n']}/{group['v']}). "
                            "Завантажте ці набори в окремих запусках, щоб не змішувати спостереження.")
        pairs[cut] = group

    if not pairs:
        explanation = " ".join(warnings) if warnings else "Не знайдено повних пар n/v."
        return {}, [], explanation + " Для обробки потрібно завантажити обидва файли однієї пари."
    return pairs, warnings, None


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
    return render_template("upload.html", line_catalog=list(LINE_CATALOG.values()), default_lines=DEFAULT_MAGNETIC_LINES)


@app.route("/process", methods=["POST"])
def process():
    files = request.files.getlist("dat_files")
    run_name = request.form.get("run_name", "").strip() or None
    manual_csv = request.files.get("manual_corrections") or request.files.get("manual_csv")

    if not files or all(f.filename == "" for f in files):
        return render_template("upload.html", line_catalog=list(LINE_CATALOG.values()), default_lines=DEFAULT_MAGNETIC_LINES, error="Будь ласка, виберіть .dat файли.")

    # Validate the uploaded names before saving anything. The calculation code
    # internally expects s{cut}n.dat/s{cut}v.dat, so c-series files are copied
    # to these names in this run only; the originals remain unchanged.
    uploads = [(f, Path(f.filename.replace("\\", "/")).name) for f in files if f.filename]
    uploaded_names = [name for _, name in uploads]
    if len(uploaded_names) != len(set(uploaded_names)):
        return render_template("upload.html", line_catalog=list(LINE_CATALOG.values()), default_lines=DEFAULT_MAGNETIC_LINES, error="Є повторні імена файлів; перейменуйте дублікати перед завантаженням.")

    pairs, warnings, err = collect_dat_pairs(uploaded_names)
    if err:
        return render_template("upload.html", line_catalog=list(LINE_CATALOG.values()), default_lines=DEFAULT_MAGNETIC_LINES, error=err)

    # Selection is explicit: the quiet reference of one flare need not exist
    # in another observation. Legacy clients can still use cut 4 if present.
    reference_choice = request.form.get("reference_cut", "legacy").strip().lower()
    if reference_choice in ("none", ""):
        reference_cut = None
    elif reference_choice == "legacy":
        reference_cut = 4 if 4 in pairs else None
    elif reference_choice.isdecimal() and int(reference_choice) in pairs:
        reference_cut = int(reference_choice)
    else:
        return render_template(
            "upload.html", line_catalog=list(LINE_CATALOG.values()), default_lines=DEFAULT_MAGNETIC_LINES,
            error="Неправильний опорний розріз. Виберіть його серед повних пар n/v у цьому завантаженні.",
        )

    # Spectral selection, published line catalogue (25.09.2026).
    selected_line_keys = request.form.getlist("magnetic_lines")
    unknown_lines = set(selected_line_keys) - set(LINE_CATALOG)
    if not selected_line_keys or unknown_lines:
        return render_template("upload.html", line_catalog=list(LINE_CATALOG.values()),
            default_lines=DEFAULT_MAGNETIC_LINES,
            error="Позначте принаймні одну з п'яти ліній металів; довільні назви не допускаються.")
    selected_line_keys = [key for key in LINE_CATALOG if key in selected_line_keys]
    halpha_diagnostic = "halpha_diagnostic" in request.form
    # Missing fields from older clients retain historical plot generation.
    plot_default = "" if "plot_options_present" in request.form else "1"
    produce_main_plots = request.form.get("plot_main", plot_default) == "1"
    produce_diagnostic_plots = request.form.get("plot_diagnostics", plot_default) == "1"
    stokes_mapping = request.form.get("stokes_mapping", "unknown")
    if stokes_mapping not in ("unknown", "n_plus", "v_plus"):
        return render_template("upload.html", line_catalog=list(LINE_CATALOG.values()),
            default_lines=DEFAULT_MAGNETIC_LINES, error="Некоректна відповідність файлів до параметрів Стокса.")
    try:
        L_step_Mm = float(request.form.get("L_step_Mm", "1"))
        L_zero_cut = float(request.form.get("L_zero_cut", "0"))
        if not (0 < L_step_Mm <= 100 and abs(L_zero_cut) <= 100000):
            raise ValueError("L")
    except (ValueError, OverflowError):
        return render_template("upload.html", line_catalog=list(LINE_CATALOG.values()),
            default_lines=DEFAULT_MAGNETIC_LINES,
            error="Некоректні параметри координати L: крок повинен бути додатним числом у Мм.")

    run_id = str(uuid.uuid4())[:8]
    run_dir = RUNS_DIR / run_id
    input_dir = run_dir / "input"
    output_dir = run_dir / "output"
    input_dir.mkdir(parents=True, exist_ok=True)
    output_dir.mkdir(parents=True, exist_ok=True)

    try:
        for f, safe_name in uploads:
            f.save(input_dir / safe_name)

        # Confirm the numerical content is readable before launching analysis.
        for cut, group in pairs.items():
            for pol in ("n", "v"):
                source_path = input_dir / group[pol]
                x, y = read_dat(source_path)
                if not (len(x) >= 10 and len(y) == len(x)):
                    raise ValueError(f"Некоректний вміст DAT-файлу: {group[pol]}")
                canonical_path = input_dir / f"s{cut}{pol}.dat"
                if source_path != canonical_path:
                    shutil.copyfile(source_path, canonical_path)

        if manual_csv and manual_csv.filename:
            manual_path = input_dir / "manual_x_corrections.csv"
            manual_csv.save(manual_path)
        else:
            manual_path = None
    except Exception as exc:
        shutil.rmtree(run_dir, ignore_errors=True)
        return render_template("upload.html", line_catalog=list(LINE_CATALOG.values()), default_lines=DEFAULT_MAGNETIC_LINES, error=f"Помилка читання DAT: {exc}")

    cuts = sorted(pairs)
    saved_names = uploaded_names

    meta = {
        "id": run_id,
        "name": run_name or f"Run {datetime.now().strftime('%Y-%m-%d %H:%M')}",
        "timestamp": datetime.now().isoformat(),
        "cuts": cuts,
        "files": saved_names,
        "pair_files": {str(cut): group for cut, group in pairs.items()},
        "reference_cut": reference_cut,
        "selected_line_keys": selected_line_keys,
        "selected_line_labels": [LINE_CATALOG[k]["label"] for k in selected_line_keys],
        "halpha_diagnostic": halpha_diagnostic,
        "plot_main": produce_main_plots,
        "plot_diagnostics": produce_diagnostic_plots,
        "stokes_mapping": stokes_mapping,
        "L_step_Mm": L_step_Mm,
        "L_zero_cut": L_zero_cut,
        "warnings": warnings,
        "status": "running",
        "error": None,
    }
    save_run_meta(run_id, meta)

    try:
        result = run_processing(input_dir, output_dir, cuts, manual_path, reference_cut=reference_cut,
             selected_line_keys=selected_line_keys, halpha_diagnostic=halpha_diagnostic,
             L_step_Mm=L_step_Mm, L_zero_cut=L_zero_cut, stokes_mapping=stokes_mapping,
             plot_main=produce_main_plots, plot_diagnostics=produce_diagnostic_plots)
        ok_cuts = {int(c['cut']) for c in result['all_calib'] if c.get('status') == 'ok'}
        failed_cuts = [cut for cut in cuts if cut not in ok_cuts]
        if reference_cut is None:
            meta['warnings'].append(
                "Відносні променеві швидкості не обчислювалися: опорний розріз не обрано. "
                "Для наступного запуску виберіть спектр спокійної ділянки Сонця, якщо він є в наборі."
            )
        elif reference_cut not in ok_cuts:
            meta['warnings'].append(
                f"Відносні променеві швидкості не обчислювалися: опорний розріз "
                f"{reference_cut} не пройшов калібрування. Перевірте його спектр і run_log.txt."
            )
        if failed_cuts:
            meta['warnings'].append(
                "Не вдалося виконати спектральну калібровку для розрізів: "
                + ", ".join(map(str, failed_cuts))
                + ". Перевірте координати ліній та run_log.txt."
            )
        if not ok_cuts:
            meta["status"] = "error"
            meta["error"] = "Жодного розрізу не вдалося калібрувати. Перевірте run_log.txt."
        else:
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
    # PDFs are generated on demand only from the graphs selected for export.
    combined_pdf_available = False

    # Summary table
    summary = read_csv_safe(output_dir / "summary_B_by_line.csv")
    origin = read_csv_safe(output_dir / "origin_B_table.csv")
    velocity = read_csv_safe(output_dir / "origin_velocity_table.csv")
    velocity_detail = read_csv_safe(output_dir / "radial_velocity_by_line.csv")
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

    export_files = gather_files(RUNS_DIR / run_id, meta)
    export_counts = available_counts(export_files)
    table_groups = build_table_groups(export_files)
    plot_groups = build_plot_groups(export_files, output_dir)
    article_plots = [
        {"filename": f, "description": label} for f, label in [
            ("article_fig2_Halpha_emission_vs_L.png", "Емісія Hα уздовж щілини"),
            ("article_fig5_Bc_vs_L.png", "Магнітне поле Bc за спектральними лініями"),
            ("article_fig6_BW_vs_Bc.png", "Порівняння Bc та BW, кореляція"),
        ] if (output_dir / f).exists()
    ]
    available_cuts = meta.get("cuts", [])
    illustration_cut = 12 if 12 in available_cuts else (available_cuts[0] if available_cuts else None)
    for cut in ([illustration_cut] if illustration_cut is not None else []):
        fig4 = f"slice_{cut:02d}/article_fig4_bisectors_selected_lines.png"
        if (output_dir / fig4).exists():
            article_plots.append({"filename": fig4,
                "description": f"Бісектори вибраних ліній, розріз {cut}"})
        for key in meta.get("selected_line_keys", []):
            for template, desc in [
                (f"slice_{cut:02d}/article_fig3_profiles_bisectors_{key}.png",
                 f"Профілі та бісектори {key}, розріз {cut}"),
                (f"slice_{cut:02d}/article_fig7_Stokes_V_gradient_{key}.png",
                 f"Стокс V і dI/dλ {key}, розріз {cut}"),
            ]:
                if (output_dir / template).exists():
                    article_plots.append({"filename": template, "description": desc})

    return render_template("run.html",
                           export_categories=EXPORT_CATEGORIES,
                           export_counts=export_counts,
                           table_groups=table_groups,
                           combined_pdf_available=combined_pdf_available,
                           plot_groups=plot_groups,
                           meta=meta,
                           article_plots=article_plots,
                           summary=summary,
                           origin=origin,
                           velocity=velocity,
                           velocity_detail=velocity_detail,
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

    diagnostic_figures = [
        {"filename": p.name, "description": (
            "Перевірка центрів лінії — " + p.stem.replace("core_debug_", "")
            if p.name.startswith("core_debug_") else
            "Перевірка швидкості — " + p.stem.replace("velocity_StokesI_halfdepth_", "")
        )}
        for p in sorted(slice_dir.glob("*.png"))
        if p.name.startswith(("core_debug_", "velocity_StokesI_halfdepth_"))
    ]
    slice_article_figures = []
    for filename in sorted(slice_dir.glob("article_fig*.png")):
        slice_article_figures.append(filename.name)

    return render_template("slice.html",
                           slice_article_figures=slice_article_figures,
                           diagnostic_figures=diagnostic_figures,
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


@app.route("/run/<run_id>/plots-pdf")
def download_combined_plots_pdf(run_id):
    meta = load_run_meta(run_id)
    if not meta:
        return "Запуск не знайдено", 404
    output_dir = RUNS_DIR / run_id / "output"
    try:
        pdf_path, page_count = ensure_combined_plots_pdf(output_dir)
    except Exception:
        app.logger.exception("Не вдалося завантажити PDF графіків")
        return "Не вдалося створити PDF із графіками цього запуску.", 500
    if pdf_path is None:
        return "У цьому запуску немає створених графіків.", 404
    return send_from_directory(str(output_dir), PDF_FILENAME, as_attachment=True,
                               download_name="Усі_графіки.pdf")


@app.route("/run/<run_id>/download/<path:filename>")
def run_download(run_id, filename):
    output_dir = RUNS_DIR / run_id / "output"
    return send_from_directory(str(output_dir), filename, as_attachment=True)




# ── User-controlled structured export of any previous run ───────────────────
@app.route("/choose-export-directory", methods=["POST"])
def choose_export_directory():
    """Native picker for when the app is opened in a regular local browser.

    The desktop launcher uses pywebview's own native folder picker instead.
    """
    try:
        import tkinter as tk
        from tkinter import filedialog

        root = tk.Tk()
        root.withdraw()
        try:
            root.attributes("-topmost", True)
            directory = filedialog.askdirectory(
                parent=root, title="Оберіть папку для збереження результатів", mustexist=True
            )
        finally:
            root.destroy()
        return jsonify({"path": directory or "", "cancelled": not bool(directory)})
    except Exception as exc:
        return jsonify({
            "error": "Не вдалося відкрити вибір папки. "
                     "Введіть шлях вручну або скористайтеся кнопкою ZIP. " + str(exc)
        }), 500


@app.route("/run/<run_id>/export-folder", methods=["POST"])
def run_export_folder(run_id):
    meta = load_run_meta(run_id)
    if not meta:
        return jsonify({"error": "Запуск не знайдено."}), 404
    selected = request.form.getlist("export_categories")
    try:
        result = export_to_folder(
            RUNS_DIR / run_id, meta, selected, request.form.get("destination_path", ""),
            selected_tables=request.form.getlist("export_tables"),
            selected_plots=request.form.getlist("export_plots"),
            plot_format=request.form.get("plot_format"),
        )
        return jsonify(result)
    except (OSError, ValueError) as exc:
        return jsonify({"error": str(exc)}), 400


@app.route("/run/<run_id>/export-zip", methods=["POST"])
def run_export_zip(run_id):
    meta = load_run_meta(run_id)
    if not meta:
        return "Запуск не знайдено", 404
    try:
        data, filename = export_to_zip(
            RUNS_DIR / run_id, meta, request.form.getlist("export_categories"),
            selected_tables=request.form.getlist("export_tables"),
            selected_plots=request.form.getlist("export_plots"),
            plot_format=request.form.get("plot_format"),
        )
    except (OSError, ValueError) as exc:
        return str(exc), 400
    return send_file(data, mimetype="application/zip", as_attachment=True,
                     download_name=filename)

@app.route("/runs/delete-all", methods=["POST"])
def delete_all_runs():
    # Require a separate explicit confirmation even if JavaScript is bypassed.
    if request.form.get("confirm_text", "").strip() != "ВИДАЛИТИ":
        return "Потрібне підтвердження очищення історії.", 400
    # Never remove runs/ itself; only delete actual run folders with meta.json.
    # Do not traverse symlinks or erase unrelated folders.
    for path in RUNS_DIR.iterdir():
        if path.is_symlink() or not path.is_dir() or not (path / "meta.json").is_file():
            continue
        shutil.rmtree(path)
    return redirect(url_for("index"))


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
