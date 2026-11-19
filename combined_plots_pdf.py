# -*- coding: utf-8 -*-
"""Combine all images generated for one Solar Flare run into ONE PDF.

Does not modify the numerical data or the PNG figures. No new dependencies:
Matplotlib and Pillow are already required by the spectral processor.
"""

from __future__ import annotations

import os
from pathlib import Path
from io import BytesIO
import re

PDF_FILENAME = "Усі_графіки.pdf"
_IMAGE_EXTENSIONS = {".png", ".jpg", ".jpeg"}
_DIAGNOSTIC_NAMES = {
    "calibrated_profiles_full.png", "h2o_after_calibration.png",
    "halpha_after_calibration.png", "velocity_sign_scheme.png",
}
_LINE_NAMES = {
    "Ti1": "Ti I 6554.223 Å",
    "Ti2": "Ti I 6556.062 Å",
    "TiII": "Ti II 6559.576 Å",
    "Fe1": "Fe I 6569.214 Å",
    "Ca1": "Ca I 6572.779 Å",
}
_PLOT_NAMES = {
    "article_fig2_Halpha_emission_vs_L.png": "Інтенсивність Hα уздовж щілини",
    "article_fig5_Bc_vs_L.png": "Магнітне поле Bc уздовж щілини",
    "article_fig6_BW_vs_Bc.png": "Порівняння магнітного поля Bc і BW",
    "article_fig4_bisectors_selected_lines.png": "Бісектори вибраних спектральних ліній",
    "Bc_vs_cut.png": "Магнітне поле Bc за розрізами",
    "BW_vs_cut.png": "Магнітне поле BW за розрізами",
    "radial_velocity_vs_cut.png": "Променеві швидкості за розрізами",
    "calibrated_profiles_full.png": "Загальний вигляд каліброваних спектрів",
    "h2o_after_calibration.png": "Перевірка калібрування за H₂O",
    "halpha_after_calibration.png": "Перевірка спектрального профілю Hα",
    "velocity_sign_scheme.png": "Перевірка прийнятого знака променевої швидкості",
}


def _is_diagnostic(path: Path) -> bool:
    name = path.name.lower()
    return (name.startswith(("core_debug_", "velocity_stokesi_halfdepth_"))
            or name in _DIAGNOSTIC_NAMES)


def _natural_key(path: Path, root: Path) -> tuple:
    rel = path.relative_to(root)
    parent = rel.parent.name
    m = re.fullmatch(r"slice_(\d+)", parent, flags=re.IGNORECASE)
    # Main plots first; overview figures before individual cuts, numerical cut order.
    # Diagnostics are collected only after all main figures.
    category = int(_is_diagnostic(path))
    cut = int(m.group(1)) if m else -1
    filename = path.name.lower()
    if filename.startswith(("article_fig3_", "article_fig4_")):
        figure_rank = 1
    elif filename.startswith("article_fig7_"):
        figure_rank = 2
    else:
        figure_rank = 3
    return (category, cut, figure_rank, filename)


def find_plot_images(output_dir: Path) -> list[Path]:
    """Use precisely the plots already generated for this run, never sample images."""
    output_dir = Path(output_dir)
    if not output_dir.is_dir():
        return []
    files = (p for p in output_dir.rglob("*")
             if p.is_file() and not p.is_symlink()
             and p.suffix.lower() in _IMAGE_EXTENSIONS)
    return sorted(files, key=lambda p: _natural_key(p, output_dir))


def _describe_image(path: Path) -> str:
    name = path.name
    if name in _PLOT_NAMES:
        return _PLOT_NAMES[name]
    for prefix, title in (
        ("article_fig3_profiles_bisectors_", "Профілі I ± V та бісектори"),
        ("article_fig7_Stokes_V_gradient_", "Стокс V і градієнт інтенсивності"),
        ("core_debug_", "Діагностика центрів лінії"),
        ("velocity_StokesI_halfdepth_", "Діагностика положень бісекторів"),
    ):
        if name.startswith(prefix):
            remainder = name[len(prefix):].rsplit(".", 1)[0]
            line = _LINE_NAMES.get(remainder, remainder.replace("_", " "))
            return f"{title}: {line}"
    return path.stem.replace("_", " ")


def ensure_combined_plots_pdf(output_dir: Path, *, rebuild: bool = False) -> tuple[Path | None, int]:
    """Create/update one PDF (one figure per page) atomically if plots exist.

    Returns (file or None, number of pages). When the run contains no plots,
    does not create an empty PDF. The original PNG files are never changed.
    """
    output_dir = Path(output_dir)
    images = find_plot_images(output_dir)
    pdf_path = output_dir / PDF_FILENAME
    if not images:
        return None, 0
    if (not rebuild and pdf_path.is_file() and pdf_path.stat().st_size > 1000
            and pdf_path.stat().st_mtime >= max(p.stat().st_mtime for p in images)):
        return pdf_path, len(images)

    # Keep all Matplotlib figures closed: large runs may contain many images.
    from matplotlib.backends.backend_pdf import PdfPages
    import matplotlib.pyplot as plt
    from PIL import Image

    output_dir.mkdir(exist_ok=True, parents=True)
    temporary = output_dir / (PDF_FILENAME + ".part")
    try:
        with PdfPages(temporary) as pdf:
            for index, src in enumerate(images, start=1):
                relative = src.relative_to(output_dir)
                cut = re.search(r"slice_(\d+)", str(relative), flags=re.IGNORECASE)
                group = "Діагностика" if _is_diagnostic(src) else "Основні графіки"
                if cut:
                    group += f"  •  Розріз {int(cut.group(1))}"
                with Image.open(src) as file:
                    rgb = file.convert("RGB")
                    # Work with a single image at a time, no interpolation of data.
                    fig = plt.figure(figsize=(11.69, 8.27), facecolor="white")
                    try:
                        plt.rcParams.setdefault("font.family", "DejaVu Sans")
                        fig.text(0.055, 0.957, _describe_image(src), fontsize=13.2,
                                 fontweight="bold", ha="left", va="top", color="#111827")
                        fig.text(0.055, 0.916, group, fontsize=9, color="#596579", ha="left")
                        ax = fig.add_axes([0.045, 0.125, 0.91, 0.765])
                        ax.imshow(rgb, interpolation="none", aspect="equal")
                        ax.set_axis_off()
                        fig.text(0.055, 0.065, relative.as_posix(), fontsize=7.3,
                                 color="#657184", ha="left", va="bottom")
                        fig.text(0.945, 0.065, f"{index} / {len(images)}", fontsize=8,
                                 color="#657184", ha="right", va="bottom")
                        pdf.savefig(fig, dpi=150, facecolor="white")
                    finally:
                        plt.close(fig)
        os.replace(temporary, pdf_path)
    finally:
        if temporary.exists():
            temporary.unlink()
    return pdf_path, len(images)


def render_selected_plots_pdf(output_dir: Path, selected: list[Path]) -> bytes:
    """Render ONLY the explicitly selected images to one in-memory PDF.

    The caller must validate the selection against this run's output directory.
    Each page contains one original plot without altering existing PNGs.
    """
    output_dir = Path(output_dir).resolve()
    if not selected:
        raise ValueError("Позначте хоча б один графік для PDF.")
    available = {p.resolve() for p in find_plot_images(output_dir)}
    selected_paths = [Path(p).resolve() for p in selected]
    if len(selected_paths) != len(set(selected_paths)) or any(p not in available for p in selected_paths):
        raise ValueError("У списку є невідомі або повторні графіки. Оновіть сторінку.")
    from matplotlib.backends.backend_pdf import PdfPages
    import matplotlib.pyplot as plt
    from PIL import Image
    buffer = BytesIO()
    with PdfPages(buffer) as pdf:
        for index, src in enumerate(selected_paths, 1):
            relative = src.relative_to(output_dir)
            cut = re.search(r"slice_(\d+)", str(relative), flags=re.IGNORECASE)
            group = "Діагностика" if _is_diagnostic(src) else "Основні графіки"
            if cut:
                group += f"  •  Розріз {int(cut.group(1))}"
            with Image.open(src) as file:
                rgb = file.convert("RGB")
                fig = plt.figure(figsize=(11.69, 8.27), facecolor="white")
                try:
                    fig.text(0.055, 0.957, _describe_image(src), fontsize=13.2,
                             fontweight="bold", ha="left", va="top", color="#111827")
                    fig.text(0.055, 0.916, group, fontsize=9, color="#596579", ha="left")
                    ax = fig.add_axes([0.045, 0.125, 0.91, 0.765])
                    ax.imshow(rgb, interpolation="none", aspect="equal")
                    ax.set_axis_off()
                    fig.text(0.055, 0.065, relative.as_posix(), fontsize=7.3,
                             color="#657184", ha="left", va="bottom")
                    fig.text(0.945, 0.065, f"{index} / {len(selected_paths)}", fontsize=8,
                             color="#657184", ha="right", va="bottom")
                    pdf.savefig(fig, dpi=150, facecolor="white")
                finally:
                    plt.close(fig)
    return buffer.getvalue()
