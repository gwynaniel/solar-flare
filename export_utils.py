# -*- coding: utf-8 -*-
"""Selective, structured export of a Solar Flare processing run.

No third-party dependencies are used here. Original result files stay unchanged.
"""

from __future__ import annotations

from collections import OrderedDict
import csv
from datetime import datetime
from io import BytesIO, StringIO
import json
from pathlib import Path
import re
import shutil
from zipfile import ZIP_DEFLATED, ZipFile

from table_labels import TABLE_SPECS, friendly_column_label, table_spec
from combined_plots_pdf import find_plot_images, render_selected_plots_pdf, _describe_image

# key -> (UI label, directory within the exported run)
EXPORT_CATEGORIES = OrderedDict([
    ("tables", ("Таблиці CSV", "Таблиці")),
    ("calibrated", ("Калібровані DAT", "Оброблені_DAT")),
    ("bisectors", ("Бісектори", "Бісектори")),
    ("line_profiles", ("DAT профілів спектральних ліній", "Профілі_ліній")),
    ("plots", ("Графіки (вибір PNG / PDF)", "Графіки")),
    ("main_plots", ("Основні наукові графіки", "Графіки/Основні")),
    ("diagnostic_plots", ("Діагностичні графіки", "Графіки/Діагностика")),
    ("plots_pdf", ("Усі графіки одним PDF", "Графіки/PDF")),
    ("latex", ("Розрахунки LaTeX", "LaTeX")),
    ("logs", ("Журнали обробки", "Журнали")),
    ("inputs", ("Оригінальні вхідні файли", "Вхідні_дані")),
    ("other", ("Інші результати", "Інші_результати")),
])


def safe_run_name(name: str) -> str:
    """Make the user's run title a legal single directory component on Windows."""
    name = re.sub(r'[<>:"/\\|?*\x00-\x1f]', "_", str(name or ""))
    name = re.sub(r"\s+", " ", name).strip(" .")[:75].rstrip(" .")
    if not name:
        name = "Запуск"
    if name.upper().split(".")[0] in {
        "CON", "PRN", "AUX", "NUL", *(f"COM{i}" for i in range(1, 10)),
        *(f"LPT{i}" for i in range(1, 10))
    }:
        name = "Запуск_" + name
    return name


def _category_for_output(path: Path) -> str:
    parts = path.parts
    name = path.name.lower()
    if name == "усі_графіки.pdf" and len(parts) == 1:
        return "plots_pdf"
    if "DAT_lines_and_bisectors" in parts:
        if name.endswith("_bisector_pairs.csv") or (
            path.suffix.lower() == ".dat" and "bisector" in name
        ):
            return "bisectors"
        if name.endswith("_line.dat"):
            return "line_profiles"
    if name.endswith("_calibrated_full.dat"):
        return "calibrated"
    if path.suffix.lower() == ".csv":
        return "tables"
    if path.suffix.lower() in (".png", ".jpg", ".jpeg", ".svg", ".pdf"):
        if (name.startswith(("core_debug_", "velocity_stokesi_halfdepth_"))
                or name in ("calibrated_profiles_full.png", "h2o_after_calibration.png",
                            "halpha_after_calibration.png", "velocity_sign_scheme.png")):
            return "diagnostic_plots"
        return "main_plots"
    if path.suffix.lower() == ".tex":
        return "latex"
    if path.suffix.lower() in (".log", ".txt"):
        return "logs"
    return "other"


def _export_relative(output_relative: Path, category: str) -> Path:
    """Keep each cut and spectral line distinguishable in the export."""
    folder = Path(EXPORT_CATEGORIES[category][1])
    if category == "plots_pdf":
        return folder / output_relative.name
    parts = output_relative.parts
    if parts[0].startswith("slice_"):
        try:
            cut_folder = f"Розріз_{int(parts[0][6:]):02d}"
        except ValueError:
            cut_folder = parts[0]
        rest = list(parts[1:])
        if rest and rest[0] == "DAT_calibrated_full":
            rest.pop(0)
        if rest and rest[0] == "DAT_lines_and_bisectors":
            rest.pop(0)
        return folder.joinpath(cut_folder, *rest)
    return folder / "Зведені" / output_relative


def gather_files(run_dir: Path, meta: dict) -> dict[str, list[tuple[Path, Path]]]:
    """Return categorized (source, export-relative path) tuples.

    Only inspect the known input/output directories. Do not follow symlinks, do not
    include duplicate calibrated DAT files, and ignore canonicalized input copies.
    """
    run_dir = Path(run_dir)
    output_dir = run_dir / "output"
    categories: dict[str, list[tuple[Path, Path]]] = {k: [] for k in EXPORT_CATEGORIES}
    if output_dir.is_dir():
        for source in sorted(output_dir.rglob("*")):
            if not source.is_file() or source.is_symlink():
                continue
            relative = source.relative_to(output_dir)
            # Processor writes a copy in the slice root and DAT_calibrated_full/.
            if (len(relative.parts) == 2 and relative.parts[0].startswith("slice_")
                    and source.name.endswith("_calibrated_full.dat")
                    and (source.parent / "DAT_calibrated_full" / source.name).is_file()):
                continue
            cat = _category_for_output(relative)
            categories[cat].append((source, _export_relative(relative, cat)))

    input_dir = run_dir / "input"
    for original in meta.get("files", []):
        # Only filenames saved by this app; protect against malformed stored meta.
        if not isinstance(original, str) or Path(original).name != original:
            continue
        source = input_dir / original
        if source.is_file() and not source.is_symlink():
            categories["inputs"].append((source, Path("Вхідні_дані") / original))
    manual = input_dir / "manual_x_corrections.csv"
    if manual.is_file() and not manual.is_symlink() and not any(
        s == manual for s, _ in categories["inputs"]
    ):
        categories["inputs"].append((manual, Path("Вхідні_дані") / manual.name))
    # Virtual category used only by the new interactive graph picker.
    categories["plots"] = categories["main_plots"] + categories["diagnostic_plots"]
    return categories


def available_counts(files_by_category: dict) -> dict[str, int]:
    return {k: len(files_by_category.get(k, [])) for k in EXPORT_CATEGORIES}


def build_table_groups(files_by_category: dict) -> list[dict]:
    """The UI lists actual available CSVs, not hypothetical options.

    A table ID is the unique relative export path from gather_files. It is
    verified again during export so POSTed paths can never read arbitrary files.
    """
    by_filename = {}
    for source, relative in files_by_category.get("tables", []):
        by_filename.setdefault(source.name, []).append({
            "id": relative.as_posix(),
            "label": _table_item_label(relative),
            "source_name": source.name,
            "default": source.name in ("origin_B_table.csv", "origin_BW_table.csv"),
        })
    ordered = list(TABLE_SPECS) + sorted(set(by_filename) - set(TABLE_SPECS))
    result = []
    for index, basename in enumerate(ordered):
        if basename not in by_filename:
            continue
        title, description, _ = table_spec(basename)
        items = sorted(by_filename[basename], key=lambda it: it["id"])
        result.append({
            "key": f"table-group-{index}",
            "title": title,
            "description": description,
            "items": items,
            "count": len(items),
            "per_slice": len(items) > 1 or any(
                "Розріз_" in item["id"] for item in items
            ),
        })
    return result


def _table_item_label(relative: Path) -> str:
    parts = relative.parts
    for piece in parts:
        if piece.startswith("Розріз_"):
            return piece.replace("_", " ")
    return "Зведена таблиця"


def _friendly_table_path(relative: Path) -> Path:
    _, _, filename = table_spec(relative.name)
    return relative.with_name(filename)


def _selected_files(files_by_category: dict, selected: list[str],
                    selected_tables: list[str] | None = None):
    chosen = list(dict.fromkeys(selected))
    # Accept a historical category name from saved form integrations.
    # The virtual "plots" category is resolved by _prepare_export below,
    # where each requested PNG and PDF page is individually validated.
    if not chosen or any(k not in EXPORT_CATEGORIES for k in chosen):
        raise ValueError("Оберіть принаймні одну коректну категорію файлів.")
    if "tables" in chosen:
        # None is retained only for callers of the old, category-only API.
        # The updated UI always submits an explicit array (possibly empty).
        candidates = {rel.as_posix() for _, rel in files_by_category["tables"]}
        if selected_tables is None:
            selected_table_ids = candidates
        else:
            selected_table_ids = set(selected_tables)
            if not selected_table_ids:
                raise ValueError("Позначте конкретні таблиці CSV для завантаження.")
            if not selected_table_ids.issubset(candidates):
                raise ValueError("Вибір таблиць містить невідомий файл. Оновіть сторінку та спробуйте ще раз.")
    else:
        selected_table_ids = set()

    result = []
    for category in chosen:
        for source, original_rel in files_by_category.get(category, []):
            if category == "tables":
                if original_rel.as_posix() not in selected_table_ids:
                    continue
                target_rel = _friendly_table_path(original_rel)
            else:
                target_rel = original_rel
            result.append((category, source, target_rel))
    if not result:
        raise ValueError("У цьому запуску немає файлів у вибраних категоріях.")
    paths = [str(rel).casefold() for _, _, rel in result]
    if len(paths) != len(set(paths)):
        raise ValueError("Є конфлікт імен файлів у структурі експорту.")
    return result



def build_plot_groups(files_by_category: dict, output_dir: Path) -> list[dict]:
    """Populate the popup with actual plots grouped by type and slice."""
    allowed = {p.resolve() for cat in ("main_plots", "diagnostic_plots")
               for p, _ in files_by_category.get(cat, [])
               if p.suffix.lower() == ".png"}
    groups = OrderedDict()
    for path in find_plot_images(output_dir):
        if path.suffix.lower() != ".png" or path.resolve() not in allowed:
            continue
        rel = path.relative_to(output_dir)
        cut_match = re.fullmatch(r"slice_(\d+)", rel.parts[0], flags=re.IGNORECASE)
        cut_title = f"Розріз {int(cut_match.group(1))}" if cut_match else "Зведені графіки"
        group_type = "Діагностичні" if path.name.lower().startswith(
            ("core_debug_", "velocity_stokesi_halfdepth_")
        ) or path.name.lower() in {"calibrated_profiles_full.png", "h2o_after_calibration.png",
                                   "halpha_after_calibration.png", "velocity_sign_scheme.png"} else "Основні"
        group_title = f"{group_type} · {cut_title}"
        if group_title not in groups:
            groups[group_title] = []
        groups[group_title].append({"id": rel.as_posix(), "label": _describe_image(path),
                                    "default": group_type == "Основні"})
    return [{"title": title, "items": values, "count": len(values)}
            for title, values in groups.items()]


def _prepare_export(run_dir: Path, meta: dict, selected: list[str],
                    selected_tables: list[str] | None,
                    selected_plots: list[str] | None, plot_format: str | None):
    """Validate user selections; return files to copy and figures for a fresh PDF."""
    files_by_category = gather_files(run_dir, meta)
    selected = list(dict.fromkeys(selected))
    if not selected or any(key not in EXPORT_CATEGORIES for key in selected):
        raise ValueError("Оберіть принаймні одну коректну категорію файлів.")
    plot_files = []
    pdf_images = []
    if "plots" in selected:
        if plot_format not in ("png", "pdf", "both"):
            raise ValueError("Оберіть формат графіків: PNG, PDF або обидва.")
        valid = {}
        output_dir = Path(run_dir) / "output"
        for cat in ("main_plots", "diagnostic_plots"):
            for src, relative in files_by_category[cat]:
                if src.suffix.lower() != ".png":
                    continue
                key = src.relative_to(output_dir).as_posix()
                valid[key] = (cat, src, relative)
        chosen_paths = list(dict.fromkeys(selected_plots or []))
        if not chosen_paths:
            raise ValueError("Позначте хоча б один графік у вікні вибору.")
        if any(key not in valid for key in chosen_paths):
            raise ValueError("Список графіків застарів. Оновіть сторінку запуску.")
        chosen_set = set(chosen_paths)
        for src in find_plot_images(output_dir):
            if src.relative_to(output_dir).as_posix() in chosen_set:
                cat, _, relative = valid[src.relative_to(output_dir).as_posix()]
                if plot_format in ("png", "both"):
                    plot_files.append((cat, src, relative))
                if plot_format in ("pdf", "both"):
                    pdf_images.append(src)
        selected = [c for c in selected if c != "plots"]
    # Older callers not supplying graph options still get their original behavior.
    rest = _selected_files(files_by_category, selected, selected_tables) if selected else []
    files = rest + plot_files
    ids = [str(rel).casefold() for _, _, rel in files]
    if len(ids) != len(set(ids)):
        raise ValueError("Деякі файли вибрано двічі для експорту.")
    if not files and not pdf_images:
        raise ValueError("Немає файлів, що відповідають вибору.")
    return files, pdf_images


def _friendly_csv_bytes(source: Path) -> bytes:
    """Copy every data cell, only localize column headers in exported copies."""
    with source.open("r", encoding="utf-8-sig", newline="") as handle:
        rows = csv.reader(handle)
        out = StringIO(newline="")
        writer = csv.writer(out, lineterminator="\n")
        header = next(rows, None)
        if header is not None:
            writer.writerow([friendly_column_label(k, source.name) for k in header])
        writer.writerows(rows)
    # BOM improves Cyrillic column-header detection in Excel on Windows.
    return out.getvalue().encode("utf-8-sig")


def _table_readme(files: list[tuple]) -> str:
    lines = [
        "ТАБЛИЦІ ЦЬОГО ЕКСПОРТУ", "=====================", "",
        "Змінено лише назви експортованих CSV і заголовки їхніх стовпців.",
        "Значення комірок, їх порядок і розрахунки не змінювалися.",
        "Оригінальні CSV доступні в папці результатів запуску додатка.",
        "У назвах: Bc — за ядрами ліній; BW — за бісекторами; Гс — гаус;",
        "мÅ — міліангстрем; vL — променева швидкість, км/с.",
        "Додатковий рядок одиниць у таблицях 'з одиницями' збережений.", "",
    ]
    for category, source, relative in files:
        if category != "tables":
            continue
        title, desc, _ = table_spec(source.name)
        lines.extend([f"{relative.as_posix()}", f"  {title}",
                      f"  {desc}", f"  Джерело: {source.name}", ""])
    return "\n".join(lines)


def _manifest(meta: dict, files: list[tuple]) -> bytes:
    return (json.dumps({
        "run_name": meta.get("name", ""),
        "run_id": meta.get("id", ""),
        "created_at": meta.get("timestamp", ""),
        "exported_at": datetime.now().isoformat(timespec="seconds"),
        "reference_cut": meta.get("reference_cut"),
        "original_input_files": meta.get("files", []),
        "note": "Внутрішній обробник у деяких назвах використовує префікс s, навіть якщо завантажена серія c. Початкові назви наведено в original_input_files.",
        "table_headers": "human_readable_ukrainian_only_in_export",
        "tables_original_names": [
            {"exported": rel.as_posix(), "original": src.name}
            for category, src, rel in files if category == "tables"
        ],
        "files_by_category": {
            category: [rel.as_posix() for key, _, rel in files if key == category]
            for category in EXPORT_CATEGORIES if any(key == category for key, _, _ in files)
        },
    }, ensure_ascii=False, indent=2) + "\n").encode("utf-8")


def export_to_folder(run_dir: Path, meta: dict, selected: list[str], destination: str,
                     selected_tables: list[str] | None = None,
                     selected_plots: list[str] | None = None,
                     plot_format: str | None = None) -> dict:
    files, pdf_images = _prepare_export(run_dir, meta, selected, selected_tables,
                                        selected_plots, plot_format)
    if not destination or not destination.strip():
        raise ValueError("Оберіть папку, в якій потрібно зберегти результати.")
    parent = Path(destination.strip().strip('"')).expanduser()
    if not parent.is_dir():
        raise ValueError("Вказана папка не існує. Виберіть наявну папку або створіть її перед експортом.")
    parent = parent.resolve()
    run_dir = Path(run_dir).resolve()
    if parent == run_dir or run_dir in parent.parents:
        raise ValueError("Не можна експортувати всередину папки поточного запуску.")
    if parent == run_dir.parent:
        raise ValueError("Не можна експортувати безпосередньо в службову папку runs.")

    base_name = safe_run_name(meta.get("name", "Запуск"))
    folder = None
    # Do not overwrite old exports, including repeated exports of the same run.
    for index in range(1, 10001):
        candidate = parent / (base_name if index == 1 else f"{base_name} ({index})")
        try:
            candidate.mkdir(exist_ok=False)
            folder = candidate
            break
        except FileExistsError:
            continue
    if folder is None:
        raise OSError("Не вдалося знайти вільну назву папки для експорту.")
    try:
        for _, src, relative in files:
            target = folder / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            if _ == "tables":
                target.write_bytes(_friendly_csv_bytes(src))
            else:
                shutil.copy2(src, target)
        if pdf_images:
            pdf_target = folder / "Графіки" / "PDF" / "Вибрані_графіки.pdf"
            pdf_target.parent.mkdir(parents=True, exist_ok=True)
            pdf_target.write_bytes(render_selected_plots_pdf(Path(run_dir) / "output", pdf_images))
        if any(cat == "tables" for cat, _, _ in files):
            (folder / "Таблиці" / "Опис_таблиць.txt").write_text(
                _table_readme(files), encoding="utf-8"
            )
        (folder / "Про_запуск.json").write_bytes(_manifest(meta, files))
    except Exception:
        shutil.rmtree(folder, ignore_errors=True)
        raise
    counts = {k: sum(cat == k for cat, _, _ in files) for k in EXPORT_CATEGORIES}
    counts["plots"] = counts["main_plots"] + counts["diagnostic_plots"] + int(bool(pdf_images))
    return {"path": str(folder), "count": len(files) + int(bool(pdf_images)), "counts": counts}


def export_to_zip(run_dir: Path, meta: dict, selected: list[str],
                  selected_tables: list[str] | None = None,
                  selected_plots: list[str] | None = None,
                  plot_format: str | None = None) -> tuple[BytesIO, str]:
    files, pdf_images = _prepare_export(run_dir, meta, selected, selected_tables,
                                        selected_plots, plot_format)
    name = safe_run_name(meta.get("name", "Запуск"))
    buf = BytesIO()
    with ZipFile(buf, "w", compression=ZIP_DEFLATED, compresslevel=6) as archive:
        for category, src, rel in files:
            arcname = (Path(name) / rel).as_posix()
            if category == "tables":
                archive.writestr(arcname, _friendly_csv_bytes(src))
            else:
                archive.write(src, arcname=arcname)
        if pdf_images:
            archive.writestr(
                (Path(name) / "Графіки" / "PDF" / "Вибрані_графіки.pdf").as_posix(),
                render_selected_plots_pdf(Path(run_dir) / "output", pdf_images)
            )
        if any(cat == "tables" for cat, _, _ in files):
            archive.writestr((Path(name) / "Таблиці" / "Опис_таблиць.txt").as_posix(),
                             _table_readme(files).encode("utf-8"))
        archive.writestr((Path(name) / "Про_запуск.json").as_posix(), _manifest(meta, files))
    buf.seek(0)
    return buf, f"{name}.zip"
