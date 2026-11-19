# -*- coding: utf-8 -*-
"""
Обробка DAT-файлів сонячного спалаху в лініях Ti, Fe, Ca.

Версія після зауважень наукового керівника:
1) Початкова прив'язка n/v виконується за телуричною H2O-лінією,
   яка знаходиться на +1400 mA праворуч від H-alpha. Вирівнювання
   робиться за нижньою половиною цієї H2O-лінії.
2) Ураховується полярність магнітного поля:
      якщо профіль v лівіше за n, то B > 0;
      якщо профіль v правіше за n, то B < 0.
   Тобто використовується signed dx = x_n - x_v.
3) Рахуються два параметри:
      B_c  — поле за розщепленням ядер/«носиків» ліній;
      B_W  — поле за середнім розщепленням бі-секторів профілів.
   У формулах використовується НАПІВрозщеплення: Delta lambda_H = (x_n - x_v)/2,
   бо таблична константа C задана для зміщення однієї sigma-компоненти, а не
   для повної відстані між профілями n і v.

Вихідні файли:
- origin_B_table.csv   — головна таблиця для Origin, за замовчуванням B_c;
- origin_Bc_table.csv  — окремо B_c;
- origin_BW_table.csv  — окремо B_W;
- summary_B_by_line.csv — повна таблиця по кожній спектральній лінії;
- повні калібровані DAT-файли без заголовків, сумісні з Profile Manipulator;
- додаткова нормалізація континууму по Y, щоб краї спектра були біля 1.
"""

from __future__ import annotations

import csv
import math
import re
import shutil
from pathlib import Path
from spectral_lines import LINE_CATALOG, DEFAULT_MAGNETIC_LINES, select_magnetic_lines
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

try:
    from scipy.ndimage import gaussian_filter1d
except Exception:  # pragma: no cover
    gaussian_filter1d = None

# =========================
# НАЛАШТУВАННЯ
# =========================
BASE_DIR = Path(__file__).resolve().parent
OUT_DIR = BASE_DIR / "results_bisectors"

CUTS = [4, 6, 8, 10, 12, 14, 16, 18, 20]

# x0_mA — табличне зміщення від H-alpha.
# Для головної таблиці беремо Ti I 6554, Fe I 6569, Ca I 6572.
# Updated 25.09.2026 catalogue. Per-run selection is passed to functions;
# never mutate these module globals while Flask serves other requests.
LINES = list(LINE_CATALOG.values())
MAIN_COLUMNS = list(DEFAULT_MAGNETIC_LINES)


C_LIGHT_KM_S = 300000.0
H_ALPHA_A = 6562.800
REFERENCE_VELOCITY_CUT = 4

# Телурична H2O-лінія з таблиці: +1400 mA від H-alpha.
H2O_EXPECTED_MA = 1400.0
H2O_SEARCH_REL_TO_HALPHA = (700.0, 2100.0)   # де шукати H2O відносно грубо знайденої H-alpha
H2O_CAL_WINDOW = (1000.0, 1800.0)            # після калібровки, де уточнювати нижню половину H2O
H2O_FINE_MAX_SHIFT_MA = 80.0
H2O_FINE_STEP_MA = 0.5

# Бі-сектор для B_W будується по кількох частинах глибини профілю.
BISECTOR_DEPTH_FRACTIONS = np.array([0.20, 0.35, 0.50, 0.65, 0.80])
CORE_BOTTOM_FRACTION = 0.70  # для B_c: нижня частина ядра/носика, 0.70 = найглибші 30% лінії

# Дуже важливо для Bc і BW:
# x_n - x_v — це повна відстань між профілями у двох кругових поляризаціях.
# У формулі B(G)=C*10^4*Delta_lambda_H(A) Delta_lambda_H — це половина цієї
# відстані, тобто зсув однієї sigma-компоненти відносно центру.
# Тому для dx у mA: B = 10*C*(dx/2) = 5*C*dx.
USE_HALF_SPLITTING_FOR_FIELD = True
FIELD_COEFF_FOR_DX_MA = 5.0 if USE_HALF_SPLITTING_FOR_FIELD else 10.0


# Для графіків і ручного контролю.
MANUAL_CORRECTIONS_FILE = BASE_DIR / "manual_x_corrections.csv"
MANUAL_TEMPLATE_FILE = BASE_DIR / "manual_x_corrections_template.csv"

# Нормалізація континууму по осі Y.
# Це відповідає ручній операції типу y-scale: y(x) -> y(x) * (a + b*x),
# тобто «повороту» профілю так, щоб лівий і правий краї континууму були біля 1.
APPLY_CONTINUUM_TILT_NORMALIZATION = True
MATCH_N_TO_V_AFTER_CONTINUUM = False  # якщо True — додатково підганяє n до v по Y
CONTINUUM_TARGET_LEVEL = 1.0
CONTINUUM_POLY_DEGREE = 1             # 1 = лінійний нахил, без викривлення спектра
CONTINUUM_BIN_WIDTH_MA = 1500.0
CONTINUUM_TOP_PERCENTILE = 82.0       # верхня обвідна континууму, але без гострих піків
CONTINUUM_X_RANGE = (-22000.0, 27000.0)
CONTINUUM_EXCLUDE_WINDOWS = [
    (-3500.0, 3500.0),   # H-alpha і її широкі крила не використовуємо для континууму
    (900.0, 1900.0),     # H2O
    (-9000.0, -8200.0),  # Ti I 6554
    (-7200.0, -6200.0),   # Ti I 6556
    (-3550.0, -2800.0),   # Ti II 6559
    (5900.0, 6900.0),    # Fe I 6569
    (9400.0, 10400.0),   # Ca I 6572
]

# =========================
# БАЗОВІ ФУНКЦІЇ
# =========================


def smooth_arr(y: np.ndarray, sigma: float) -> np.ndarray:
    if len(y) < 5 or sigma <= 0:
        return y.copy()
    if gaussian_filter1d is not None:
        return gaussian_filter1d(y, sigma=sigma, mode="nearest")
    radius = max(1, int(3 * sigma))
    xx = np.arange(-radius, radius + 1)
    ker = np.exp(-0.5 * (xx / sigma) ** 2)
    ker /= ker.sum()
    return np.convolve(y, ker, mode="same")


def read_dat(path: Path) -> Tuple[np.ndarray, np.ndarray]:
    """Читає перші 2 числові колонки DAT. Заголовки/текст пропускає."""
    xs, ys = [], []
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            s = s.replace(",", ".")
            parts = re.split(r"[\s;\t]+", s)
            if len(parts) < 2:
                continue
            try:
                xs.append(float(parts[0]))
                ys.append(float(parts[1]))
            except Exception:
                continue
    if len(xs) < 10:
        raise ValueError(f"Не вдалося прочитати DAT: {path}")
    x = np.asarray(xs, dtype=float)
    y = np.asarray(ys, dtype=float)
    order = np.argsort(x)
    return x[order], y[order]


def save_dat_no_header(path: Path, x: np.ndarray, y: np.ndarray) -> None:
    """DAT для Profile Manipulator: тільки числа, без заголовків і #."""
    path.parent.mkdir(parents=True, exist_ok=True)
    data = np.column_stack([x, y])
    np.savetxt(path, data, fmt="%.12E", delimiter="\t")


def find_pair_files(base_dir: Path, cut: int) -> Tuple[Optional[Path], Optional[Path]]:
    def choose(kind: str) -> Optional[Path]:
        exact = base_dir / f"s{cut}{kind}.dat"
        if exact.exists():
            return exact
        candidates = sorted(base_dir.glob(f"s{cut}{kind}*.dat"))
        return candidates[0] if candidates else None
    return choose("n"), choose("v")


def interp_on(x_from: np.ndarray, y_from: np.ndarray, x_to: np.ndarray) -> np.ndarray:
    return np.interp(x_to, x_from, y_from, left=np.nan, right=np.nan)


def local_linear_baseline(xx: np.ndarray, yy: np.ndarray) -> np.ndarray:
    n = len(xx)
    k = max(8, n // 5)
    edge_idx = np.r_[0:k, n - k:n]
    try:
        p = np.polyfit(xx[edge_idx], yy[edge_idx], 1)
        return np.polyval(p, xx)
    except Exception:
        return np.full_like(yy, float(np.nanmedian(yy)))


# =========================
# ПОШУК H-alpha І H2O
# =========================


def detect_halpha_raw(x: np.ndarray, y: np.ndarray, kind: str = "") -> Tuple[float, str]:
    """
    H-alpha потрібна тільки як грубий орієнтир, щоб знайти телуричну H2O.
    Фінальна прив'язка робиться НЕ за H-alpha, а за H2O.
    """
    if np.nanmin(x) < -5000 and np.nanmax(x) > 5000:
        lo, hi = -2500.0, 2500.0
    else:
        # Для сирих файлів 0..46617 положення H-alpha у n і v смугах різне.
        # Якщо не врахувати тип поляризації, можна випадково взяти не той широкий профіль
        # і потім знайти неправильну H2O.
        if str(kind).lower() == "n":
            lo, hi = 21000.0, 22500.0
        elif str(kind).lower() == "v":
            lo, hi = 18800.0, 20200.0
        else:
            lo, hi = 17500.0, 24000.0

    mask = (x >= lo) & (x <= hi)
    xx, yy = x[mask], y[mask]
    if len(xx) < 100:
        i = int(np.nanargmax(np.abs(y - np.nanmedian(y))))
        return float(x[i]), "fallback"

    ys = smooth_arr(yy, max(4, len(yy) // 120))
    base = local_linear_baseline(xx, ys)
    residual = ys - base

    margin = max(30, len(xx) // 12)
    idx = np.arange(margin, len(xx) - margin)
    if len(idx) == 0:
        idx = np.arange(len(xx))
    j = idx[np.argmax(np.abs(residual[idx]))]

    sign = 1.0 if residual[j] >= 0 else -1.0
    arr = sign * residual
    peak = arr[j]
    thr = 0.45 * peak
    left = j
    while left > 0 and arr[left] > thr:
        left -= 1
    right = j
    while right < len(xx) - 1 and arr[right] > thr:
        right += 1
    ids = np.arange(left + 1, right)
    if len(ids) > 5:
        w = np.maximum(arr[ids] - thr, 0)
        center = float(np.sum(xx[ids] * w) / np.sum(w))
    else:
        center = float(xx[j])
    return center, ("emission" if sign > 0 else "absorption") + f"; search={lo:g}..{hi:g}"


def absorption_bottom_center(
    x: np.ndarray,
    y: np.ndarray,
    lo: float,
    hi: float,
    bottom_fraction: float = 0.50,
) -> Tuple[Optional[float], dict]:
    """
    Центр абсорбційної лінії за нижньою частиною профілю.
    bottom_fraction=0.50 означає: беремо нижню половину глибини лінії.
    """
    mask = (x >= lo) & (x <= hi)
    xx, yy = x[mask], y[mask]
    info = {"lo": lo, "hi": hi, "n_points": int(len(xx)), "depth": np.nan, "quality": "bad"}
    if len(xx) < 30:
        return None, info

    ys = smooth_arr(yy, 2.0)
    base = local_linear_baseline(xx, ys)
    depth_arr = base - ys  # positive for absorption
    core_i = int(np.nanargmax(depth_arr))
    max_depth = float(depth_arr[core_i])
    info["depth"] = max_depth
    if not np.isfinite(max_depth) or max_depth <= 0:
        return None, info

    threshold = bottom_fraction * max_depth
    # Беремо зв'язну область нижньої половини навколо ядра.
    left = core_i
    while left > 0 and depth_arr[left] >= threshold:
        left -= 1
    right = core_i
    while right < len(xx) - 1 and depth_arr[right] >= threshold:
        right += 1
    ids = np.arange(left + 1, right)
    if len(ids) < 3:
        center = float(xx[core_i])
        info["quality"] = "minimum_only"
        return center, info

    w = np.maximum(depth_arr[ids] - threshold, 0.0)
    if np.sum(w) <= 0:
        center = float(np.mean(xx[ids]))
    else:
        center = float(np.sum(xx[ids] * w) / np.sum(w))
    info.update({"quality": "bottom_half", "x_min": float(xx[core_i]), "x_left": float(xx[ids[0]]), "x_right": float(xx[ids[-1]])})
    return center, info


def detect_h2o_raw(x: np.ndarray, y: np.ndarray, halpha_guess: float) -> Tuple[Optional[float], dict]:
    lo = halpha_guess + H2O_SEARCH_REL_TO_HALPHA[0]
    hi = halpha_guess + H2O_SEARCH_REL_TO_HALPHA[1]
    center_bottom, info = absorption_bottom_center(x, y, lo, hi, bottom_fraction=0.50)
    # Для нульової прив'язки беремо саме ядро телуричної H2O (x_min),
    # а нижню половину використовуємо на наступному кроці для оптимального суміщення форм.
    center = info.get("x_min", center_bottom)
    info["halpha_guess"] = halpha_guess
    info["bottom_half_center"] = center_bottom
    return center, info


def normalized_absorption_profile(x: np.ndarray, y: np.ndarray, lo: float, hi: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    mask = (x >= lo) & (x <= hi)
    xx, yy = x[mask], y[mask]
    if len(xx) < 20:
        return xx, yy * np.nan, yy * np.nan
    ys = smooth_arr(yy, 1.5)
    base = local_linear_baseline(xx, ys)
    depth = base - ys
    maxd = np.nanmax(depth)
    if not np.isfinite(maxd) or maxd <= 0:
        norm = np.full_like(depth, np.nan)
    else:
        norm = depth / maxd
    return xx, norm, ys


def fine_align_h2o_lower_half(
    x_ref: np.ndarray, y_ref: np.ndarray,
    x_mov: np.ndarray, y_mov: np.ndarray,
) -> Tuple[float, float]:
    """
    Оптимально суміщає нижні половинки H2O. Повертає shift для рухомого профілю:
    x_mov_new = x_mov + shift.
    """
    grid = np.arange(H2O_CAL_WINDOW[0], H2O_CAL_WINDOW[1] + 1.0, 1.0)
    xr, nr, _ = normalized_absorption_profile(x_ref, y_ref, *H2O_CAL_WINDOW)
    if len(xr) < 20:
        return 0.0, np.nan
    ref_norm = np.interp(grid, xr, nr, left=np.nan, right=np.nan)
    # Нижня половина = там, де глибина H2O >= 0.5 від максимуму.
    lower_mask_ref = np.isfinite(ref_norm) & (ref_norm >= 0.50)
    if np.count_nonzero(lower_mask_ref) < 8:
        lower_mask_ref = np.isfinite(ref_norm) & (ref_norm >= 0.35)
    if np.count_nonzero(lower_mask_ref) < 8:
        return 0.0, np.nan

    shifts = np.arange(-H2O_FINE_MAX_SHIFT_MA, H2O_FINE_MAX_SHIFT_MA + H2O_FINE_STEP_MA, H2O_FINE_STEP_MA)
    best_shift, best_score = 0.0, np.inf
    for sh in shifts:
        xm, nm, _ = normalized_absorption_profile(x_mov + sh, y_mov, *H2O_CAL_WINDOW)
        if len(xm) < 20:
            continue
        mov_norm = np.interp(grid, xm, nm, left=np.nan, right=np.nan)
        mask = lower_mask_ref & np.isfinite(mov_norm)
        if np.count_nonzero(mask) < 8:
            continue
        score = float(np.nanmean((ref_norm[mask] - mov_norm[mask]) ** 2))
        if score < best_score:
            best_score, best_shift = score, float(sh)
    return best_shift, best_score


# =========================
# Y-нормалізація, Bc, BW
# =========================



def continuum_mask_for_fit(x: np.ndarray) -> np.ndarray:
    mask = np.isfinite(x) & (x >= CONTINUUM_X_RANGE[0]) & (x <= CONTINUUM_X_RANGE[1])
    for lo, hi in CONTINUUM_EXCLUDE_WINDOWS:
        mask &= ~((x >= lo) & (x <= hi))
    return mask


def edge_continuum_level(x: np.ndarray, y: np.ndarray, lo: float, hi: float) -> float:
    m = (x >= lo) & (x <= hi) & np.isfinite(y)
    if np.count_nonzero(m) < 20:
        return np.nan
    return float(np.nanpercentile(y[m], CONTINUUM_TOP_PERCENTILE))


def continuum_tilt_normalize(x: np.ndarray, y: np.ndarray) -> Tuple[np.ndarray, dict]:
    """
    Вирівнює нахил континууму по Y: будує лінійну верхню обвідну континууму
    і ділить профіль на неї. Після цього краї спектра мають бути близько 1.

    Це не змінює x-координати ліній, отже знак і величина розщеплення не
    створюються штучно. Корекція потрібна для правильних бі-секторів і для
    того, щоб профілі виглядали так, як після ручного Y-scale у Profile Manipulator.
    """
    info = {
        "applied": False,
        "continuum_poly_degree": CONTINUUM_POLY_DEGREE,
        "continuum_poly_c0": np.nan,
        "continuum_poly_c1": np.nan,
        "left_level_before": edge_continuum_level(x, y, CONTINUUM_X_RANGE[0], CONTINUUM_X_RANGE[0] + 3500),
        "right_level_before": edge_continuum_level(x, y, CONTINUUM_X_RANGE[1] - 4500, CONTINUUM_X_RANGE[1]),
        "left_level_after": np.nan,
        "right_level_after": np.nan,
        "n_continuum_points": 0,
    }
    if not APPLY_CONTINUUM_TILT_NORMALIZATION:
        info["left_level_after"] = info["left_level_before"]
        info["right_level_after"] = info["right_level_before"]
        return y.copy(), info

    ys = smooth_arr(y, 2.0)
    base_mask = continuum_mask_for_fit(x) & np.isfinite(ys)
    if np.count_nonzero(base_mask) < 100:
        return y.copy(), info

    xmin, xmax = CONTINUUM_X_RANGE
    edges = np.arange(xmin, xmax + CONTINUUM_BIN_WIDTH_MA, CONTINUUM_BIN_WIDTH_MA)
    cx, cy = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = base_mask & (x >= lo) & (x < hi)
        if np.count_nonzero(m) < 25:
            continue
        vals = ys[m]
        # верхня обвідна: поглинальні провали ігноруємо, але гострі викиди не беремо як максимум
        cy.append(float(np.nanpercentile(vals, CONTINUUM_TOP_PERCENTILE)))
        cx.append(float(np.nanmedian(x[m])))

    cx = np.asarray(cx, dtype=float)
    cy = np.asarray(cy, dtype=float)
    good = np.isfinite(cx) & np.isfinite(cy) & (cy > 0)
    if np.count_nonzero(good) < max(3, CONTINUUM_POLY_DEGREE + 2):
        return y.copy(), info

    # Робастний лінійний фіт: прибираємо бінові точки, які явно потрапили на сильні лінії/артефакти.
    for _ in range(4):
        coeff = np.polyfit(cx[good], cy[good], CONTINUUM_POLY_DEGREE)
        pred = np.polyval(coeff, cx)
        resid = cy - pred
        med = np.nanmedian(resid[good])
        mad = np.nanmedian(np.abs(resid[good] - med))
        sigma = 1.4826 * mad if np.isfinite(mad) and mad > 0 else np.nanstd(resid[good])
        if not np.isfinite(sigma) or sigma <= 0:
            break
        new_good = good & (np.abs(resid - med) <= max(3.0 * sigma, 0.08 * np.nanmedian(cy[good])))
        if np.count_nonzero(new_good) < max(3, CONTINUUM_POLY_DEGREE + 2):
            break
        if np.array_equal(new_good, good):
            break
        good = new_good

    coeff = np.polyfit(cx[good], cy[good], CONTINUUM_POLY_DEGREE)
    cont = np.polyval(coeff, x)
    med_cont = float(np.nanmedian(cont[np.isfinite(cont)])) if np.any(np.isfinite(cont)) else np.nan
    if not np.isfinite(med_cont) or med_cont <= 0 or np.nanmin(cont) <= 0:
        return y.copy(), info

    y_corr = CONTINUUM_TARGET_LEVEL * y / cont
    info["applied"] = True
    info["n_continuum_points"] = int(np.count_nonzero(good))
    # Для degree=1 polyfit повертає [b, a], тобто continuum = b*x + a.
    if len(coeff) >= 2:
        info["continuum_poly_c0"] = float(coeff[-1])
        info["continuum_poly_c1"] = float(coeff[-2])
    else:
        info["continuum_poly_c0"] = float(coeff[-1])
        info["continuum_poly_c1"] = 0.0
    info["left_level_after"] = edge_continuum_level(x, y_corr, CONTINUUM_X_RANGE[0], CONTINUUM_X_RANGE[0] + 3500)
    info["right_level_after"] = edge_continuum_level(x, y_corr, CONTINUUM_X_RANGE[1] - 4500, CONTINUUM_X_RANGE[1])
    return y_corr, info


def y_stretch_to_reference(
    x_ref: np.ndarray, y_ref: np.ndarray,
    x_mov: np.ndarray, y_mov: np.ndarray,
) -> Tuple[np.ndarray, float, float]:
    """Лінійне y_new = scale*y + shift, лише для зручного порівняння і стабільних бі-секторів."""
    windows = [(-21000, -11000), (-5000, 5000), (3000, 13000), (15000, 26000)]
    rr, mm = [], []
    for lo, hi in windows:
        m = (x_ref >= lo) & (x_ref <= hi)
        if np.count_nonzero(m) < 50:
            continue
        xx = x_ref[m]
        yr = interp_on(x_ref, y_ref, xx)
        ym = interp_on(x_mov, y_mov, xx)
        good = np.isfinite(yr) & np.isfinite(ym)
        if np.count_nonzero(good) > 50:
            rr.append(yr[good])
            mm.append(ym[good])
    if not rr:
        return y_mov.copy(), 1.0, 0.0
    ref = np.concatenate(rr)
    mov = np.concatenate(mm)
    good = np.isfinite(ref) & np.isfinite(mov)
    if np.count_nonzero(good) < 100:
        return y_mov.copy(), 1.0, 0.0
    # Робастно: прибираємо дуже гострі піки.
    lo_r, hi_r = np.percentile(ref[good], [1, 99])
    good &= (ref >= lo_r) & (ref <= hi_r)
    if np.count_nonzero(good) < 100:
        return y_mov.copy(), 1.0, 0.0
    A = np.vstack([mov[good], np.ones(np.count_nonzero(good))]).T
    scale, shift = np.linalg.lstsq(A, ref[good], rcond=None)[0]
    scale, shift = float(scale), float(shift)
    if not np.isfinite(scale) or not (0.05 <= abs(scale) <= 20.0) or not np.isfinite(shift):
        scale = 1.0
        shift = float(np.nanmedian(ref[good]) - np.nanmedian(mov[good]))
    return scale * y_mov + shift, scale, shift


def line_core_position(x: np.ndarray, y: np.ndarray, line: dict) -> Tuple[Optional[float], dict]:
    lo, hi = line["window"]
    x0 = float(line["x0_mA"])
    mask = (x >= lo) & (x <= hi)
    xx, yy = x[mask], y[mask]
    info = {"n_points": int(len(xx)), "depth": np.nan, "status": "bad"}
    if len(xx) < 30:
        info["status"] = "too_few_points"
        return None, info
    ys = smooth_arr(yy, 1.6)
    base = local_linear_baseline(xx, ys)
    depth = base - ys
    # ядро шукаємо біля табличного положення, щоб не зловити сусідню лінію
    core_zone = (xx >= x0 - 250.0) & (xx <= x0 + 250.0)
    if np.count_nonzero(core_zone) < 5:
        core_zone = np.ones_like(xx, dtype=bool)
    zone_idx = np.where(core_zone)[0]
    j = zone_idx[int(np.nanargmax(depth[core_zone]))]
    maxd = float(depth[j])
    info["depth"] = maxd
    if not np.isfinite(maxd) or maxd <= 0:
        info["status"] = "no_absorption_depth"
        return None, info
    threshold = CORE_BOTTOM_FRACTION * maxd
    left = j
    while left > 0 and depth[left] >= threshold:
        left -= 1
    right = j
    while right < len(xx) - 1 and depth[right] >= threshold:
        right += 1
    ids = np.arange(left + 1, right)
    if len(ids) >= 3:
        w = np.maximum(depth[ids] - threshold, 0.0)
        center = float(np.sum(xx[ids] * w) / np.sum(w)) if np.sum(w) > 0 else float(np.mean(xx[ids]))
        status = "bottom_core_center"
    else:
        center = float(xx[j])
        status = "minimum"
    info.update({"status": status, "x_min": float(xx[j]), "x_left": float(xx[ids[0]]) if len(ids) else float(xx[j]), "x_right": float(xx[ids[-1]]) if len(ids) else float(xx[j])})
    return center, info


def bisector_points_for_line(x: np.ndarray, y: np.ndarray, line: dict) -> Optional[pd.DataFrame]:
    lo, hi = line["window"]
    x0 = float(line["x0_mA"])
    mask = (x >= lo) & (x <= hi)
    xx, yy = x[mask], y[mask]
    if len(xx) < 40:
        return None
    ys = smooth_arr(yy, 1.8)
    base = local_linear_baseline(xx, ys)
    depth = base - ys
    core_zone = (xx >= x0 - 260.0) & (xx <= x0 + 260.0)
    if np.count_nonzero(core_zone) < 5:
        core_zone = np.ones_like(xx, dtype=bool)
    zone_idx = np.where(core_zone)[0]
    core_i = zone_idx[int(np.nanargmax(depth[core_zone]))]
    maxd = float(depth[core_i])
    if not np.isfinite(maxd) or maxd <= 0.005:
        return None

    # У рівнях працюємо в нормалізованій глибині, щоб y-scale не псував результат.
    norm_depth = depth / maxd
    rows = []
    for frac in BISECTOR_DEPTH_FRACTIONS:
        target = float(frac)

        def crossing(xa: np.ndarray, da: np.ndarray, side: str) -> Optional[float]:
            s = da - target
            idx = np.where(s[:-1] * s[1:] <= 0)[0]
            if len(idx) == 0:
                return None
            i = int(idx[-1] if side == "left" else idx[0])
            if da[i + 1] == da[i]:
                return float((xa[i] + xa[i + 1]) / 2)
            return float(xa[i] + (target - da[i]) * (xa[i + 1] - xa[i]) / (da[i + 1] - da[i]))

        xl = crossing(xx[:core_i + 1], norm_depth[:core_i + 1], "left")
        xr = crossing(xx[core_i:], norm_depth[core_i:], "right")
        if xl is None or xr is None or not (xr > xl):
            continue
        rows.append({"fraction_of_depth": target, "x_left": xl, "x_right": xr, "x_bisector": 0.5 * (xl + xr)})
    if len(rows) < 2:
        return None
    return pd.DataFrame(rows)



def stokes_i_average_profile(
    x_n: np.ndarray,
    y_n: np.ndarray,
    x_v: np.ndarray,
    y_v: np.ndarray,
    x_window: Optional[Tuple[float, float]] = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """Повертає профіль Стокса I = [(I+V)+(I-V)]/2 на спільній x-сітці."""
    x_n = np.asarray(x_n, dtype=float)
    y_n = np.asarray(y_n, dtype=float)
    x_v = np.asarray(x_v, dtype=float)
    y_v = np.asarray(y_v, dtype=float)

    lo = max(float(np.nanmin(x_n)), float(np.nanmin(x_v)))
    hi = min(float(np.nanmax(x_n)), float(np.nanmax(x_v)))
    if x_window is not None:
        lo = max(lo, float(x_window[0]))
        hi = min(hi, float(x_window[1]))
    if not np.isfinite(lo) or not np.isfinite(hi) or hi <= lo:
        return np.array([], dtype=float), np.array([], dtype=float)

    dn = np.diff(x_n[np.isfinite(x_n)])
    dv = np.diff(x_v[np.isfinite(x_v)])
    dn = dn[dn > 0]
    dv = dv[dv > 0]
    steps = []
    if len(dn): steps.append(float(np.nanmedian(dn)))
    if len(dv): steps.append(float(np.nanmedian(dv)))
    step = max(steps) if steps else 1.0
    if not np.isfinite(step) or step <= 0:
        step = 1.0

    x_common = np.arange(lo, hi + 0.25 * step, step, dtype=float)
    yn = interp_on(x_n, y_n, x_common)
    yv = interp_on(x_v, y_v, x_common)
    good = np.isfinite(x_common) & np.isfinite(yn) & np.isfinite(yv)
    x_common = x_common[good]
    y_i = 0.5 * (yn[good] + yv[good])
    return x_common, y_i


def bisector_at_depth_fraction(
    x: np.ndarray,
    y: np.ndarray,
    line: dict,
    fraction: float = 0.50,
) -> Tuple[Optional[float], dict]:
    """Положення бісектора профілю на заданій частці повної глибини лінії."""
    lo, hi = line["window"]
    x0 = float(line["x0_mA"])
    mask = (x >= lo) & (x <= hi) & np.isfinite(x) & np.isfinite(y)
    xx, yy = np.asarray(x[mask], dtype=float), np.asarray(y[mask], dtype=float)
    info = {
        "status": "failed", "fraction_of_depth": float(fraction),
        "x_left_mA": np.nan, "x_right_mA": np.nan,
        "x_bisector_mA": np.nan, "max_depth": np.nan,
    }
    if len(xx) < 40:
        info["status"] = "too_few_points"
        return None, info

    ys = smooth_arr(yy, 1.8)
    baseline = local_linear_baseline(xx, ys)
    depth = baseline - ys
    core_zone = (xx >= x0 - 260.0) & (xx <= x0 + 260.0)
    if np.count_nonzero(core_zone) < 5:
        core_zone = np.ones_like(xx, dtype=bool)
    zone_idx = np.where(core_zone)[0]
    core_i = zone_idx[int(np.nanargmax(depth[core_zone]))]
    max_depth = float(depth[core_i])
    info["max_depth"] = max_depth
    if not np.isfinite(max_depth) or max_depth <= 0.005:
        info["status"] = "no_absorption_depth"
        return None, info

    norm_depth = depth / max_depth
    target = float(fraction)

    def crossing(xa: np.ndarray, da: np.ndarray, prefer_last: bool) -> Optional[float]:
        s = da - target
        ids = np.where(s[:-1] * s[1:] <= 0)[0]
        if len(ids) == 0:
            return None
        idx = int(ids[-1] if prefer_last else ids[0])
        d0, d1 = float(da[idx]), float(da[idx + 1])
        x0c, x1c = float(xa[idx]), float(xa[idx + 1])
        if d1 == d0:
            return 0.5 * (x0c + x1c)
        return x0c + (target - d0) * (x1c - x0c) / (d1 - d0)

    xl = crossing(xx[:core_i + 1], norm_depth[:core_i + 1], True)
    xr = crossing(xx[core_i:], norm_depth[core_i:], False)
    if xl is None or xr is None or not np.isfinite(xl) or not np.isfinite(xr) or xr <= xl:
        info["status"] = "crossing_failed"
        return None, info

    xb = 0.5 * (xl + xr)
    info.update({
        "status": "ok",
        "x_left_mA": float(xl),
        "x_right_mA": float(xr),
        "x_bisector_mA": float(xb),
        "target_normalized_depth": target,
    })
    return float(xb), info


def plot_velocity_stokes_i_debug(
    slice_dir: Path,
    cut: int,
    line: dict,
    x_i: np.ndarray,
    y_i: np.ndarray,
    info: dict,
) -> None:
    """Діагностичний рисунок положення бісектора Стокса I на половинній глибині."""
    try:
        safe_name = line["label"].replace(" ", "_").replace(".", "_")
        lo, hi = line["window"]
        mask = (x_i >= lo) & (x_i <= hi)
        fig, ax = plt.subplots(figsize=(8.2, 4.3))
        ax.plot(x_i[mask], y_i[mask], "k-", lw=1.2, label=r"Стокс $I=(n+v)/2$")
        xl = float(info.get("x_left_mA", np.nan))
        xr = float(info.get("x_right_mA", np.nan))
        xb = float(info.get("x_bisector_mA", np.nan))
        if np.isfinite(xl): ax.axvline(xl, color="0.45", ls=":", lw=1.0, label="ліве крило, 1/2 глибини")
        if np.isfinite(xr): ax.axvline(xr, color="0.45", ls=":", lw=1.0, label="праве крило, 1/2 глибини")
        if np.isfinite(xb): ax.axvline(xb, color="black", ls="--", lw=1.5, label="середня точка бісектора")
        ax.set_title(f"Розріз {cut}: центр для променевої швидкості — {line['label']}")
        ax.set_xlabel("x, mÅ від H-alpha")
        ax.set_ylabel("Відносна інтенсивність")
        ax.grid(True, alpha=0.25)
        ax.legend(loc="best", fontsize=8)
        fig.tight_layout()
        fig.savefig(slice_dir / f"velocity_StokesI_halfdepth_{safe_name}.png", dpi=180)
        plt.close(fig)
    except Exception:
        pass


def plot_velocity_sign_scheme(output_dir: Path) -> None:
    """Допоміжна схема для перевірки знаків доплерівських швидкостей."""
    fig = None
    try:
        fig, ax = plt.subplots(figsize=(10.0, 4.8))
        ax.set_xlim(-11.5, 11.5)
        ax.set_ylim(-1.8, 2.2)
        ax.axhline(0, color="black", lw=1.2)
        positions = {"Ti I": -9.81, "H2O": 0.0, "Fe I": 4.96, "Ca I": 8.47}
        for label, xpos in positions.items():
            ax.vlines(xpos, -0.20, 0.55, color="black", lw=2.0)
            ax.text(xpos, 0.72, label, ha="center", va="bottom", fontsize=11)
        ax.annotate("синя область: підйом, vL < 0", xy=(-9.2, -0.55), xytext=(-2.0, -0.55),
                    arrowprops=dict(arrowstyle="->", lw=1.4), ha="right", va="center")
        ax.annotate("червона область: опускання, vL > 0", xy=(9.2, -1.05), xytext=(2.0, -1.05),
                    arrowprops=dict(arrowstyle="->", lw=1.4), ha="left", va="center")
        ax.text(-5.1, 1.55, "Ti I: віддаль зростає -> зсув ліворуч -> vL < 0", ha="center")
        ax.text(5.3, 1.55, "Fe I, Ca I: віддаль зростає -> зсув праворуч -> vL > 0", ha="center")
        ax.set_xlabel("Спектральна координата відносно телуричної H2O")
        ax.set_yticks([])
        ax.set_title("Схема визначення знака променевої швидкості")
        for spine in ["left", "right", "top"]:
            ax.spines[spine].set_visible(False)
        fig.tight_layout()
        fig.savefig(Path(output_dir) / "velocity_sign_scheme.png", dpi=200)
    finally:
        if fig is not None:
            plt.close(fig)


def plot_core_debug(
    slice_dir: Path,
    cut: int,
    line: dict,
    x_n: np.ndarray,
    y_n: np.ndarray,
    x_v: np.ndarray,
    y_v: np.ndarray,
    xcn: Optional[float],
    xcv: Optional[float],
    dx_c: float,
    delta_lambda_c: float,
    B_c: float,
) -> None:
    """Діагностичний графік: що саме взято як ядро/«носик» для Bc."""
    try:
        safe_name = line["label"].replace(" ", "_").replace(".", "_")
        lo, hi = line["window"]
        fig, ax = plt.subplots(figsize=(8.5, 4.2))
        mn = (x_n >= lo) & (x_n <= hi)
        mv = (x_v >= lo) & (x_v <= hi)
        ax.plot(x_n[mn], y_n[mn], "k-", lw=1.0, label="n")
        ax.plot(x_v[mv], y_v[mv], "b-", lw=1.0, label="v")
        ax.axvline(float(line["x0_mA"]), color="gray", lw=0.8, ls=":", label="табл. положення")
        if xcn is not None and np.isfinite(xcn):
            ax.axvline(xcn, color="black", lw=1.2, ls="--", label="ядро n")
        if xcv is not None and np.isfinite(xcv):
            ax.axvline(xcv, color="blue", lw=1.2, ls="--", label="ядро v")
        txt = f"dx=n-v={dx_c:.3f} mÅ\nΔλ_H=dx/2={delta_lambda_c:.3f} mÅ\nBc={B_c:.2f} G"
        ax.text(0.02, 0.04, txt, transform=ax.transAxes, va="bottom", ha="left",
                bbox=dict(boxstyle="round", facecolor="white", alpha=0.8), fontsize=9)
        ax.set_title(f"Розріз {cut}: Bc за ядрами — {line['label']}")
        ax.set_xlabel("x, mÅ від H-alpha")
        ax.set_ylabel("інтенсивність")
        ax.grid(True, alpha=0.25)
        ax.legend(loc="best")
        fig.tight_layout()
        fig.savefig(slice_dir / f"core_debug_{safe_name}.png", dpi=180)
        plt.close(fig)
    except Exception:
        pass


def compute_line_result(cut: int, line: dict, x_n: np.ndarray, y_n: np.ndarray, x_v: np.ndarray, y_v: np.ndarray, slice_dir: Path, plot_diagnostics=True) -> dict:
    label = line["label"]
    safe_name = label.replace(" ", "_").replace(".", "_")
    line_dir = slice_dir / "DAT_lines_and_bisectors" / safe_name
    line_dir.mkdir(parents=True, exist_ok=True)

    lo, hi = line["window"]
    mn = (x_n >= lo) & (x_n <= hi)
    mv = (x_v >= lo) & (x_v <= hi)
    save_dat_no_header(line_dir / f"s{cut}n_{safe_name}_line.dat", x_n[mn], y_n[mn])
    save_dat_no_header(line_dir / f"s{cut}v_{safe_name}_line.dat", x_v[mv], y_v[mv])

    # B_c: ядро/носик.
    xcn, info_n = line_core_position(x_n, y_n, line)
    xcv, info_v = line_core_position(x_v, y_v, line)
    dx_c = np.nan
    delta_lambda_c = np.nan
    B_c = np.nan
    status_c = "ok"
    if xcn is None or xcv is None:
        status_c = f"core_failed_n={info_n.get('status')}_v={info_v.get('status')}"
    else:
        dx_c = float(xcn - xcv)  # v лівіше n => додатне B
        delta_lambda_c = 0.5 * dx_c if USE_HALF_SPLITTING_FOR_FIELD else dx_c
        B_c = 10.0 * float(line["C"]) * delta_lambda_c

    # B_W: бі-сектори всього профілю.
    b_n = bisector_points_for_line(x_n, y_n, line)
    b_v = bisector_points_for_line(x_v, y_v, line)
    dx_w = np.nan
    delta_lambda_w = np.nan
    B_w = np.nan
    status_w = "ok"
    nlev = 0
    if b_n is None or b_v is None:
        status_w = "bisector_failed"
    else:
        save_dat_no_header(line_dir / f"s{cut}n_{safe_name}_bisector.dat", b_n["x_bisector"].to_numpy(), b_n["fraction_of_depth"].to_numpy())
        save_dat_no_header(line_dir / f"s{cut}v_{safe_name}_bisector.dat", b_v["x_bisector"].to_numpy(), b_v["fraction_of_depth"].to_numpy())
        nlev = min(len(b_n), len(b_v))
        dx_each = b_n["x_bisector"].to_numpy()[:nlev] - b_v["x_bisector"].to_numpy()[:nlev]
        pairs = pd.DataFrame({
            "level_index": np.arange(1, nlev + 1),
            "fraction_of_depth": b_n["fraction_of_depth"].to_numpy()[:nlev],
            "x_n_bisector_mA": b_n["x_bisector"].to_numpy()[:nlev],
            "x_v_bisector_mA": b_v["x_bisector"].to_numpy()[:nlev],
            "dx_signed_mA__xn_minus_xv": dx_each,
        })
        pairs.to_csv(line_dir / f"s{cut}_{safe_name}_bisector_pairs.csv", index=False, encoding="utf-8-sig")
        good = np.isfinite(dx_each)
        if np.count_nonzero(good) >= 2:
            dx_w = float(np.mean(dx_each[good]))
            delta_lambda_w = 0.5 * dx_w if USE_HALF_SPLITTING_FOR_FIELD else dx_w
            B_w = 10.0 * float(line["C"]) * delta_lambda_w
        else:
            status_w = "too_few_bisector_levels"

    # Центр лінії для променевої швидкості за уточненим алгоритмом:
    # 1) формуємо Стокс I = (n+v)/2 на спільній сітці;
    # 2) будуємо бісектор Стокса I;
    # 3) беремо його середню точку на половинній глибині лінії.
    x_center_for_velocity = np.nan
    velocity_center_method = "failed"
    velocity_bisector_status = "failed"
    x_i, y_i = stokes_i_average_profile(x_n, y_n, x_v, y_v, line["window"])
    velocity_info = {}
    if len(x_i) >= 40:
        save_dat_no_header(line_dir / f"s{cut}I_{safe_name}_line.dat", x_i, y_i)
        x_half, velocity_info = bisector_at_depth_fraction(x_i, y_i, line, 0.50)
        velocity_bisector_status = str(velocity_info.get("status", "failed"))
        if x_half is not None and np.isfinite(x_half):
            x_center_for_velocity = float(x_half)
            velocity_center_method = "Stokes_I_bisector_at_half_depth"
            save_dat_no_header(
                line_dir / f"s{cut}I_{safe_name}_bisector_half_depth.dat",
                np.asarray([x_center_for_velocity]),
                np.asarray([0.50]),
            )
        if plot_diagnostics:
            plot_velocity_stokes_i_debug(slice_dir, cut, line, x_i, y_i, velocity_info)

    # Резервний варіант потрібний лише коли половинний бісектор технічно не побудувався.
    if (not np.isfinite(x_center_for_velocity)) and (xcn is not None) and (xcv is not None):
        x_center_for_velocity = float(0.5 * (xcn + xcv))
        velocity_center_method = "core_midpoint_fallback"

    polarity = ""
    if np.isfinite(dx_c):
        if dx_c > 0:
            polarity = "+ (v лівіше n)"
        elif dx_c < 0:
            polarity = "- (v правіше n)"
        else:
            polarity = "0"

    if plot_diagnostics:
        plot_core_debug(slice_dir, cut, line, x_n, y_n, x_v, y_v, xcn, xcv, dx_c, delta_lambda_c, B_c)

    return {
        "cut": cut,
        "line_key": line["key"],
        "line": label,
        "element": line["element"],
        "C": line["C"],
        "x_core_n_mA": xcn if xcn is not None else np.nan,
        "x_core_v_mA": xcv if xcv is not None else np.nan,
        "dx_c_signed_mA__xn_minus_xv_full_separation": dx_c,
        "delta_lambda_c_mA_used_in_formula": delta_lambda_c,
        "B_c_G": B_c,
        "polarity_from_Bc": polarity,
        "status_Bc": status_c,
        "dx_W_signed_mA__xn_minus_xv_full_separation": dx_w,
        "delta_lambda_W_mA_used_in_formula": delta_lambda_w,
        "B_W_G": B_w,
        "status_BW": status_w,
        "n_bisector_levels": nlev,
        "x_center_for_velocity_mA": x_center_for_velocity,
        "velocity_center_method": velocity_center_method,
        "velocity_bisector_status": velocity_bisector_status,
        "velocity_half_depth_fraction": 0.50,
        "velocity_x_left_halfdepth_mA": velocity_info.get("x_left_mA", np.nan),
        "velocity_x_right_halfdepth_mA": velocity_info.get("x_right_mA", np.nan),
        "lambda_A": float(line["lambda_A"]),
    }


# =========================
# РУЧНІ ПОПРАВКИ І ТАБЛИЦІ
# =========================


def load_manual_corrections(corrections_file: Optional[Path] = None) -> Dict[int, Dict[str, float]]:
    path = corrections_file if corrections_file is not None else MANUAL_CORRECTIONS_FILE
    if path is None or not Path(path).exists():
        return {}
    df = pd.read_csv(path)
    out: Dict[int, Dict[str, float]] = {}
    for _, row in df.iterrows():
        try:
            cut = int(row.get("cut"))
        except Exception:
            continue
        def val(name: str) -> float:
            try:
                v = row.get(name, np.nan)
                if pd.isna(v) or v == "":
                    return np.nan
                return float(v)
            except Exception:
                return np.nan
        out[cut] = {
            "n_h2o_raw": val("n_h2o_raw"),
            "v_h2o_raw": val("v_h2o_raw"),
            "n_extra_x_mA": 0.0 if pd.isna(val("n_extra_x_mA")) else val("n_extra_x_mA"),
            "v_extra_x_mA": 0.0 if pd.isna(val("v_extra_x_mA")) else val("v_extra_x_mA"),
        }
    return out


def write_manual_template(rows: List[dict], template_file: Optional[Path] = None) -> None:
    path = template_file if template_file is not None else MANUAL_TEMPLATE_FILE
    df = pd.DataFrame(rows)
    if not path.exists():
        df.to_csv(path, index=False, encoding="utf-8-sig")


def origin_table_from_summary(summary: pd.DataFrame, cuts: List[int], value_col: str, selected_lines=None) -> pd.DataFrame:
    keys = [line["key"] for line in (selected_lines or LINES)]
    rows = []
    for cut in cuts:
        row = {"Номер розрізу": cut, **{key: "" for key in keys}}
        if len(summary):
            part = summary[summary["cut"] == cut]
            for col in keys:
                vals = pd.to_numeric(part.loc[part["line_key"] == col, value_col], errors="coerce").dropna()
                if len(vals):
                    row[col] = f"{vals.iloc[0]:.2f}"
        rows.append(row)
    return pd.DataFrame(rows)


def write_origin_tables(out_dir: Path, summary: pd.DataFrame, cuts: List[int], selected_lines=None) -> None:
    keys = [line["key"] for line in (selected_lines or LINES)]
    bc = origin_table_from_summary(summary, cuts, "B_c_G", selected_lines)
    bw = origin_table_from_summary(summary, cuts, "B_W_G", selected_lines)
    bc.to_csv(out_dir / "origin_Bc_table.csv", index=False, encoding="utf-8-sig")
    bw.to_csv(out_dir / "origin_BW_table.csv", index=False, encoding="utf-8-sig")
    # Головна таблиця — B_c, бо керівник питає саме Bc(G) на прикладі.
    bc.to_csv(out_dir / "origin_B_table.csv", index=False, encoding="utf-8-sig")
    with open(out_dir / "origin_B_table_with_units.csv", "w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(["Номер розрізу", *keys])
        w.writerow(["", *["Bc(Gs)" for _ in keys]])
        for _, r in bc.iterrows():
            w.writerow([r["Номер розрізу"], *[r[k] for k in keys]])


def plot_B_table(out_dir: Path, df: pd.DataFrame, value_name: str, filename: str) -> None:
    try:
        fig, ax = plt.subplots(figsize=(8, 4.8))
        x = pd.to_numeric(df["Номер розрізу"], errors="coerce")
        for idx, col in enumerate(c for c in df.columns if c != "Номер розрізу"):
            marker = ["s", "o", "^", "D", "v"][idx % 5]
            y = pd.to_numeric(df[col].replace("", np.nan), errors="coerce")
            ax.plot(x, y, marker=marker, lw=1.2, label=col)
        ax.axhline(0, color="gray", lw=0.8)
        ax.set_xlabel("Номер розрізу")
        ax.set_ylabel(f"{value_name}, Gs")
        ax.grid(True, alpha=0.25)
        ax.legend()
        fig.tight_layout()
        fig.savefig(out_dir / filename, dpi=180)
        plt.close(fig)
    except Exception:
        pass


# =========================
# ГРАФІКИ ПРОФІЛІВ
# =========================


def plot_full(slice_dir: Path, cut: int, x_n: np.ndarray, y_n: np.ndarray, x_v: np.ndarray, y_v: np.ndarray, selected_lines=None) -> None:
    fig, ax = plt.subplots(figsize=(13, 5))
    ax.plot(x_n, y_n, "k-", lw=0.8, label=f"s{cut}n calibrated")
    ax.plot(x_v, y_v, "b-", lw=0.8, label=f"s{cut}v calibrated")
    ax.axvline(0, color="gray", lw=0.8, ls="--", label="H-alpha lab")
    ax.axvline(H2O_EXPECTED_MA, color="green", lw=0.8, ls=":", label="H2O +1400")
    for ln in (selected_lines or LINES):
        ax.axvline(ln["x0_mA"], color="red", lw=0.6, alpha=0.35)
    ax.set_xlim(-22000, 27000)
    ax.set_xlabel("x, mA від H-alpha")
    ax.set_ylabel("Normalized intensity")
    ax.set_title(f"Розріз {cut}: калібровка за H2O")
    ax.grid(True, alpha=0.25)
    ax.legend(loc="best")
    fig.tight_layout()
    fig.savefig(slice_dir / "calibrated_profiles_full.png", dpi=180)
    plt.close(fig)


def plot_h2o(slice_dir: Path, cut: int, x_n: np.ndarray, y_n: np.ndarray, x_v: np.ndarray, y_v: np.ndarray) -> None:
    fig, ax = plt.subplots(figsize=(8, 4))
    for x, y, color, lab in [(x_n, y_n, "k", "n"), (x_v, y_v, "b", "v")]:
        m = (x >= 1000) & (x <= 1800)
        ax.plot(x[m], y[m], color=color, lw=1.0, label=lab)
    ax.axvline(H2O_EXPECTED_MA, color="green", lw=0.8, ls=":")
    ax.set_title(f"Розріз {cut}: H2O після суміщення нижніх половинок")
    ax.set_xlabel("x, mA")
    ax.grid(True, alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(slice_dir / "h2o_after_calibration.png", dpi=180)
    plt.close(fig)


def plot_halpha(slice_dir: Path, cut: int, x_n: np.ndarray, y_n: np.ndarray, x_v: np.ndarray, y_v: np.ndarray) -> None:
    fig, ax = plt.subplots(figsize=(10, 4))
    for x, y, color, lab in [(x_n, y_n, "k", "n"), (x_v, y_v, "b", "v")]:
        m = (x >= -3500) & (x <= 3500)
        ax.plot(x[m], y[m], color=color, lw=0.9, label=lab)
    ax.axvline(0, color="gray", lw=0.8, ls="--")
    ax.set_title(f"Розріз {cut}: H-alpha після H2O-калібровки")
    ax.grid(True, alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(slice_dir / "halpha_after_calibration.png", dpi=180)
    plt.close(fig)


# =========================
# ОСНОВНА ОБРОБКА
# =========================


def process_cut(
    cut: int,
    manual: Dict[int, Dict[str, float]],
    base_dir: Optional[Path] = None,
    out_dir: Optional[Path] = None,
    selected_lines=None,
    halpha_diagnostic=True,
    plot_diagnostics=True,
) -> Tuple[List[dict], dict, List[str]]:
    if base_dir is None:
        base_dir = BASE_DIR
    if out_dir is None:
        out_dir = OUT_DIR
    logs: List[str] = []
    n_file, v_file = find_pair_files(base_dir, cut)
    if n_file is None or v_file is None:
        return [], {"cut": cut, "status": "missing_pair"}, [f"[skip] Розріз {cut}: немає пари n/v"]

    slice_dir = out_dir / f"slice_{cut:02d}"
    slice_dir.mkdir(parents=True, exist_ok=True)

    x_n_raw, y_n_raw = read_dat(n_file)
    x_v_raw, y_v_raw = read_dat(v_file)

    ha_n, ha_info_n = detect_halpha_raw(x_n_raw, y_n_raw, "n")
    ha_v, ha_info_v = detect_halpha_raw(x_v_raw, y_v_raw, "v")

    h2_n_auto, h2_info_n = detect_h2o_raw(x_n_raw, y_n_raw, ha_n)
    h2_v_auto, h2_info_v = detect_h2o_raw(x_v_raw, y_v_raw, ha_v)

    man = manual.get(cut, {})
    h2_n = man.get("n_h2o_raw", np.nan) if man else np.nan
    h2_v = man.get("v_h2o_raw", np.nan) if man else np.nan
    if not np.isfinite(h2_n):
        h2_n = h2_n_auto
    if not np.isfinite(h2_v):
        h2_v = h2_v_auto
    if h2_n is None or h2_v is None or not np.isfinite(h2_n) or not np.isfinite(h2_v):
        logs.append(f"[error] cut {cut}: не знайдено H2O для n або v")
        return [], {"cut": cut, "status": "h2o_failed"}, logs

    # Головна прив'язка: H2O -> +1400 mA для обох поляризацій.
    x_n = x_n_raw - float(h2_n) + H2O_EXPECTED_MA
    x_v = x_v_raw - float(h2_v) + H2O_EXPECTED_MA
    y_n = y_n_raw.copy()
    y_v = y_v_raw.copy()

    # Тонке суміщення саме нижніх половинок H2O: рухаємо n відносно v.
    h2_fine_shift, h2_fine_score = fine_align_h2o_lower_half(x_v, y_v, x_n, y_n)
    x_n = x_n + h2_fine_shift

    # Ручні додаткові поправки, якщо користувач вказав.
    n_manual = float(man.get("n_extra_x_mA", 0.0) or 0.0) if man else 0.0
    v_manual = float(man.get("v_extra_x_mA", 0.0) or 0.0) if man else 0.0
    x_n = x_n + n_manual
    x_v = x_v + v_manual

    # Y-нормалізація континууму: «поворот» профілю по осі Y, щоб краї були біля 1.
    # Робимо окремо для n і v, щоб не змінювати відносне положення ліній по X.
    y_n, cont_info_n = continuum_tilt_normalize(x_n, y_n)
    y_v, cont_info_v = continuum_tilt_normalize(x_v, y_v)

    # Додаткове підганяння n до v по Y зазвичай НЕ потрібне після нормалізації континууму.
    # Якщо його ввімкнути, це може знову трохи зсунути континуум від 1.
    if MATCH_N_TO_V_AFTER_CONTINUUM:
        y_n, y_scale, y_shift = y_stretch_to_reference(x_v, y_v, x_n, y_n)
    else:
        y_scale, y_shift = 1.0, 0.0

    h2_n_after, _ = absorption_bottom_center(x_n, y_n, *H2O_CAL_WINDOW, bottom_fraction=0.50)
    h2_v_after, _ = absorption_bottom_center(x_v, y_v, *H2O_CAL_WINDOW, bottom_fraction=0.50)

    # Збереження повних каліброваних DAT.
    save_dat_no_header(slice_dir / f"s{cut}n_calibrated_full.dat", x_n, y_n)
    save_dat_no_header(slice_dir / f"s{cut}v_calibrated_full.dat", x_v, y_v)
    full_dir = slice_dir / "DAT_calibrated_full"
    save_dat_no_header(full_dir / f"s{cut}n_calibrated_full.dat", x_n, y_n)
    save_dat_no_header(full_dir / f"s{cut}v_calibrated_full.dat", x_v, y_v)

    if plot_diagnostics:
        plot_full(slice_dir, cut, x_n, y_n, x_v, y_v, selected_lines)
        plot_h2o(slice_dir, cut, x_n, y_n, x_v, y_v)
    if halpha_diagnostic:
        if plot_diagnostics:
            plot_halpha(slice_dir, cut, x_n, y_n, x_v, y_v)
        # The line-centre intensity relative to continuum (continuum is 1
        # after normalization). Used for an article-Fig.2-like plot.
        i_n = float(np.interp(0.0, x_n, y_n)) if min(x_n) <= 0 <= max(x_n) else np.nan
        i_v = float(np.interp(0.0, x_v, y_v)) if min(x_v) <= 0 <= max(x_v) else np.nan
        i0 = float(np.nanmean([i_n, i_v])) if np.isfinite([i_n, i_v]).any() else np.nan
        pd.DataFrame([{"cut":cut, "I0_over_Icont":i0,
                       "I0_over_Icont_n":i_n, "I0_over_Icont_v":i_v,
                       "coordinate_mA":0.0, "continuum_normalized":True}]).to_csv(
            slice_dir / "halpha_emission.csv", index=False, encoding="utf-8-sig")

    calib_info = {
        "cut": cut,
        "status": "ok",
        "n_file": str(n_file),
        "v_file": str(v_file),
        "halpha_n_raw_guess": ha_n,
        "halpha_v_raw_guess": ha_v,
        "halpha_info_n": ha_info_n,
        "halpha_info_v": ha_info_v,
        "h2o_n_raw_auto_bottom_half": h2_n_auto,
        "h2o_v_raw_auto_bottom_half": h2_v_auto,
        "h2o_n_raw_used": h2_n,
        "h2o_v_raw_used": h2_v,
        "x_shift_n_H2O_to_1400": H2O_EXPECTED_MA - float(h2_n),
        "x_shift_v_H2O_to_1400": H2O_EXPECTED_MA - float(h2_v),
        "h2o_fine_shift_applied_to_n": h2_fine_shift,
        "h2o_fine_score": h2_fine_score,
        "manual_n_extra_x_mA": n_manual,
        "manual_v_extra_x_mA": v_manual,
        "h2o_n_after": h2_n_after,
        "h2o_v_after": h2_v_after,
        "h2o_after_difference_n_minus_v": (h2_n_after - h2_v_after) if h2_n_after is not None and h2_v_after is not None else np.nan,
        "y_n_scale_to_v": y_scale,
        "y_n_shift_to_v": y_shift,
        "h2o_n_depth": h2_info_n.get("depth", np.nan),
        "h2o_v_depth": h2_info_v.get("depth", np.nan),
    }
    # Додаємо параметри нормалізації континууму в діагностику.
    for prefix, ci in [("n", cont_info_n), ("v", cont_info_v)]:
        for k, v in ci.items():
            calib_info[f"{prefix}_continuum_{k}"] = v
    pd.DataFrame([calib_info]).to_csv(slice_dir / "calibration_info.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame([
        {"polarization": "n", **cont_info_n},
        {"polarization": "v", **cont_info_v},
    ]).to_csv(slice_dir / "continuum_normalization_info.csv", index=False, encoding="utf-8-sig")

    line_results = [compute_line_result(cut, line, x_n, y_n, x_v, y_v, slice_dir, plot_diagnostics) for line in (selected_lines or LINES)]
    pd.DataFrame(line_results).to_csv(slice_dir / "line_summary.csv", index=False, encoding="utf-8-sig")

    logs.append(f"=== Розріз {cut} ===")
    logs.append(f"H-alpha rough n={ha_n:.2f} ({ha_info_n}); v={ha_v:.2f} ({ha_info_v})")
    logs.append(f"H2O raw used n={float(h2_n):.2f}; v={float(h2_v):.2f}")
    logs.append(f"H2O fine lower-half shift applied to n = {h2_fine_shift:.2f} mA; score={h2_fine_score}")
    logs.append(f"H2O after n={h2_n_after}; v={h2_v_after}; diff n-v={calib_info['h2o_after_difference_n_minus_v']}")
    logs.append(
        f"Continuum Y normalization n: left {cont_info_n.get('left_level_before')} -> {cont_info_n.get('left_level_after')}, "
        f"right {cont_info_n.get('right_level_before')} -> {cont_info_n.get('right_level_after')}"
    )
    logs.append(
        f"Continuum Y normalization v: left {cont_info_v.get('left_level_before')} -> {cont_info_v.get('left_level_after')}, "
        f"right {cont_info_v.get('right_level_before')} -> {cont_info_v.get('right_level_after')}"
    )
    logs.append(f"Extra Y match n to v: y_new={y_scale:.5g}*y + {y_shift:.5g}")
    for r in line_results:
        logs.append(
            f"{r['line']}: Bc={r['B_c_G']:.2f} G, dx_c={r['dx_c_signed_mA__xn_minus_xv_full_separation']:.3f} mA, "
            f"{r['polarity_from_Bc']}; BW={r['B_W_G']:.2f} G, dxW={r['dx_W_signed_mA__xn_minus_xv_full_separation']:.3f} mA"
        )
    return line_results, calib_info, logs



# =========================
# LATEX-ЗВІТ З РОЗРАХУНКАМИ
# =========================

def _tex_escape(value) -> str:
    """Мінімальне екранування тексту для LaTeX."""
    s = "" if value is None else str(value)
    repl = {
        "\\": r"\textbackslash{}",
        "&": r"\&",
        "%": r"\%",
        "$": r"\$",
        "#": r"\#",
        "_": r"\_",
        "{": r"\{",
        "}": r"\}",
        "~": r"\textasciitilde{}",
        "^": r"\textasciicircum{}",
    }
    return "".join(repl.get(ch, ch) for ch in s)


def _fmt_tex_num(value, ndigits: int = 2) -> str:
    try:
        v = float(value)
        if not np.isfinite(v):
            return "---"
        return f"{v:.{ndigits}f}"
    except Exception:
        if value is None or str(value).strip() == "":
            return "---"
        return _tex_escape(value)


def _latex_table(headers: List[str], rows: List[List[object]], caption: str = "", label: str = "") -> str:
    """Створює просту LaTeX-таблицю без pandas.to_latex і без Jinja2."""
    spec = "c" + "r" * (len(headers) - 1)
    out = []
    out.append(r"\begin{table}[h!]")
    out.append(r"\centering")
    out.append(r"\small")
    if caption:
        out.append(rf"\caption{{{caption}}}")
    if label:
        out.append(rf"\label{{{label}}}")
    out.append(rf"\begin{{tabular}}{{{spec}}}")
    out.append(r"\hline")
    out.append(" & ".join(str(h) for h in headers) + r" \\")
    out.append(r"\hline")
    for row in rows:
        out.append(" & ".join(_fmt_tex_num(v) if isinstance(v, (int, float, np.integer, np.floating)) else _tex_escape(v) for v in row) + r" \\")
    out.append(r"\hline")
    out.append(r"\end{tabular}")
    out.append(r"\end{table}")
    return "\n".join(out)


def generate_latex_calculation_report(output_dir: Path, summary: pd.DataFrame, calib: pd.DataFrame, cuts: List[int], selected_lines=None) -> None:
    """
    Створює LaTeX-файли з формулами і таблицями розрахунків.

    Файли:
    - calculations_insert.tex — фрагмент для вставки в диплом;
    - calculations_full.tex   — повний мінімальний документ для перевірки компіляції.
    """
    selected_lines = selected_lines if selected_lines is not None else LINES
    keys = [line["key"] for line in selected_lines]
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    if summary is None:
        summary = pd.DataFrame()
    if calib is None:
        calib = pd.DataFrame()

    if not isinstance(summary, pd.DataFrame):
        summary = pd.DataFrame(summary)
    if not isinstance(calib, pd.DataFrame):
        calib = pd.DataFrame(calib)

    # Якщо в старій версії summary немає delta_lambda, відновлюємо з dx/2.
    summary = summary.copy()
    if len(summary):
        if "delta_lambda_c_mA_used_in_formula" not in summary.columns:
            if "dx_c_signed_mA__xn_minus_xv_full_separation" in summary.columns:
                summary["delta_lambda_c_mA_used_in_formula"] = pd.to_numeric(
                    summary["dx_c_signed_mA__xn_minus_xv_full_separation"], errors="coerce"
                ) / 2.0
            elif "dx_c_signed_mA__xn_minus_xv" in summary.columns:
                summary["delta_lambda_c_mA_used_in_formula"] = pd.to_numeric(
                    summary["dx_c_signed_mA__xn_minus_xv"], errors="coerce"
                ) / 2.0
        if "delta_lambda_W_mA_used_in_formula" not in summary.columns:
            if "dx_W_signed_mA__xn_minus_xv_full_separation" in summary.columns:
                summary["delta_lambda_W_mA_used_in_formula"] = pd.to_numeric(
                    summary["dx_W_signed_mA__xn_minus_xv_full_separation"], errors="coerce"
                ) / 2.0
            elif "dx_W_signed_mA__xn_minus_xv" in summary.columns:
                summary["delta_lambda_W_mA_used_in_formula"] = pd.to_numeric(
                    summary["dx_W_signed_mA__xn_minus_xv"], errors="coerce"
                ) / 2.0

    lines = []
    lines.append(r"% Автоматично створено програмою обробки спектрів сонячного спалаху.")
    lines.append(r"% Цей файл можна вставити в дипломну роботу командою \input{calculations_insert.tex}.")
    lines.append("")
    lines.append(r"\section{Методика розрахунків магнітного поля}")
    lines.append("")
    lines.append(r"Початкова прив'язка спектрів у поляризаціях \(n\) та \(v\) виконувалась за телуричною лінією водяної пари \(H_2O\), що розташована на відстані \(+1400~\mathrm{m\AA}\) праворуч від центра лінії \(H\alpha\). Центр реперної лінії визначався за нижньою половиною її профілю, оскільки саме ця частина є найбільш чутливою до взаємного зміщення двох поляризаційних спектрів.")
    lines.append("")
    lines.append(r"Для кожного профілю виконувалося перетворення шкали \(x\):")
    lines.append(r"\begin{equation}")
    lines.append(r"x_{\mathrm{cal}} = x_{\mathrm{raw}} - x^{\mathrm{raw}}_{H_2O} + 1400,")
    lines.append(r"\label{eq:h2o_calibration}")
    lines.append(r"\end{equation}")
    lines.append(r"де \(x^{\mathrm{raw}}_{H_2O}\) --- знайдене положення телуричної лінії у відповідному профілі. Після цього нижні половини лінії \(H_2O\) у спектрах \(n\) і \(v\) додатково суміщувались малим зсувом по осі \(x\).")
    lines.append("")
    lines.append(r"Знак магнітного поля визначався за взаємним положенням профілів у поляризаціях \(n\) та \(v\). У програмі використано signed-зміщення")
    lines.append(r"\begin{equation}")
    lines.append(r"\Delta x = x_n - x_v.")
    lines.append(r"\label{eq:signed_dx}")
    lines.append(r"\end{equation}")
    lines.append(r"Якщо профіль \(v\) розташований лівіше профілю \(n\), то \(x_v < x_n\), \(\Delta x>0\), і магнітне поле вважається додатним. Якщо профіль \(v\) зміщений правіше відносно \(n\), то \(\Delta x<0\), і поле має від'ємну полярність.")
    lines.append("")
    lines.append(r"Оскільки вимірювана відстань між профілями \(n\) та \(v\) відповідає повному розщепленню двох \(\sigma\)-компонент, у формулу для магнітного поля підставлялося напіврозщеплення:")
    lines.append(r"\begin{equation}")
    lines.append(r"\Delta\lambda_H = \frac{\Delta x}{2}.")
    lines.append(r"\label{eq:half_splitting}")
    lines.append(r"\end{equation}")
    lines.append(r"Для шкали \(x\), заданої у \(\mathrm{m\AA}\), магнітне поле обчислювалося за формулою")
    lines.append(r"\begin{equation}")
    lines.append(r"B = 10\,C\,\Delta\lambda_H,")
    lines.append(r"\label{eq:B_formula}")
    lines.append(r"\end{equation}")
    lines.append(r"де \(C\) --- таблична стала для відповідної спектральної лінії, а \(B\) отримується у гаусах.")
    lines.append("")
    lines.append(r"У роботі розрізнялися два параметри магнітного поля. Поле \(B_c\) визначалось за розщепленням ядер, або ``носиків'', спектральних ліній:")
    lines.append(r"\begin{equation}")
    lines.append(r"B_c = 10\,C\,\frac{x_{n,c}-x_{v,c}}{2}.")
    lines.append(r"\label{eq:Bc_formula}")
    lines.append(r"\end{equation}")
    lines.append(r"Поле \(B_W\) визначалось за середнім розщепленням бісекторів профілю:")
    lines.append(r"\begin{equation}")
    lines.append(r"B_W = 10\,C\,\frac{\left< x_{n,W,i}-x_{v,W,i}\right>}{2},")
    lines.append(r"\label{eq:BW_formula}")
    lines.append(r"\end{equation}")
    lines.append(r"де усереднення виконується за вибраними рівнями профілю лінії.")
    lines.append("")

    coeff_rows = []
    for line in selected_lines:
        coeff_rows.append([line["element"], line["label"], float(line["x0_mA"]), float(line["C"])])
    lines.append(_latex_table(
        ["Позначення", "Спектральна лінія", r"\(\lambda-\lambda_{H\alpha}\), m\AA", r"\(C\)"],
        coeff_rows,
        "Спектральні лінії та сталі, використані для розрахунку магнітного поля.",
        "tab:line_constants"
    ))
    lines.append("")

    # Калібрувальна таблиця.
    if len(calib):
        calib_rows = []
        for _, r in calib.iterrows():
            calib_rows.append([
                int(r.get("cut")) if pd.notna(r.get("cut")) else "",
                _fmt_tex_num(r.get("h2o_n_raw_used"), 2),
                _fmt_tex_num(r.get("h2o_v_raw_used"), 2),
                _fmt_tex_num(r.get("h2o_n_after"), 2),
                _fmt_tex_num(r.get("h2o_v_after"), 2),
                _fmt_tex_num(r.get("h2o_after_difference_n_minus_v"), 3),
            ])
        lines.append(_latex_table(
            ["Розріз", r"\(H_2O_n^{raw}\)", r"\(H_2O_v^{raw}\)", r"\(H_2O_n\) після", r"\(H_2O_v\) після", r"\(\Delta H_2O\)"],
            calib_rows,
            r"Контроль суміщення телуричної лінії \(H_2O\) після калібрування.",
            "tab:h2o_calibration"
        ))
        lines.append("")

    # Зведені таблиці Bc / BW.
    def make_pivot_rows(value_col: str):
        rows = []
        for cut in cuts:
            row = [cut]
            for key in keys:
                val = np.nan
                if len(summary):
                    part = summary[(summary.get("cut") == cut) & (summary.get("line_key") == key)]
                    if len(part) and value_col in part.columns:
                        val = pd.to_numeric(part[value_col], errors="coerce").dropna()
                        val = val.iloc[0] if len(val) else np.nan
                row.append(_fmt_tex_num(val, 2))
            rows.append(row)
        return rows

    if len(summary):
        lines.append(_latex_table(
            ["Розріз", *[line["label"] for line in selected_lines]],
            make_pivot_rows("B_c_G"),
            r"Зведена таблиця магнітного поля \(B_c\), визначеного за ядрами спектральних ліній.",
            "tab:Bc_results"
        ))
        lines.append("")
        lines.append(_latex_table(
            ["Розріз", *[line["label"] for line in selected_lines]],
            make_pivot_rows("B_W_G"),
            r"Зведена таблиця магнітного поля \(B_W\), визначеного за бісекторами профілів.",
            "tab:BW_results"
        ))
        lines.append("")

        detail_rows = []
        for _, r in summary.iterrows():
            detail_rows.append([
                int(r.get("cut")) if pd.notna(r.get("cut")) else "",
                r.get("line_key", ""),
                _fmt_tex_num(r.get("delta_lambda_c_mA_used_in_formula"), 3),
                _fmt_tex_num(r.get("B_c_G"), 2),
                _fmt_tex_num(r.get("delta_lambda_W_mA_used_in_formula"), 3),
                _fmt_tex_num(r.get("B_W_G"), 2),
            ])
        lines.append(_latex_table(
            ["Розріз", "Лінія", r"\(\Delta\lambda_c\), m\AA", r"\(B_c\), Гс", r"\(\Delta\lambda_W\), m\AA", r"\(B_W\), Гс"],
            detail_rows,
            "Проміжні значення напіврозщеплення та магнітного поля для кожної лінії.",
            "tab:detailed_B_results"
        ))
        lines.append("")

    lines.append(r"\noindent У подальшій інтерпретації основною величиною для порівняння з графіками \(B_c(L)\) є \(B_c\), оскільки вона відповідає розщепленню ядер спектральних ліній. Величина \(B_W\) наведена додатково як оцінка поля за ширшою частиною профілю.")
    lines.append("")

    insert_text = "\n".join(lines)

    full_text = "\n".join([
        r"\documentclass[14pt,a4paper]{extarticle}",
        r"\usepackage[utf8]{inputenc}",
        r"\usepackage[T2A]{fontenc}",
        r"\usepackage[ukrainian]{babel}",
        r"\usepackage{amsmath,amssymb}",
        r"\usepackage{geometry}",
        r"\geometry{left=2.54cm,right=1.27cm,top=2cm,bottom=2cm}",
        r"\begin{document}",
        insert_text,
        r"\end{document}",
        ""
    ])

    (output_dir / "calculations_insert.tex").write_text(insert_text, encoding="utf-8")
    (output_dir / "calculations_full.tex").write_text(full_text, encoding="utf-8")



# =========================
# ПРОМЕНЕВІ ШВИДКОСТІ
# =========================

def _line_meta_by_key() -> Dict[str, dict]:
    return {line["key"]: line for line in LINES}


def compute_radial_velocity_outputs(output_dir: Path, summary: pd.DataFrame, calib: pd.DataFrame, cuts: List[int], reference_cut: int = REFERENCE_VELOCITY_CUT, selected_lines=None, plot_main=True) -> pd.DataFrame:
    """
    Окрема функція для визначення променевих швидкостей за алгоритмом керівника.

    Центр сонячної лінії визначається за бісектором усередненого профілю
    Стокса I=(n+v)/2 на половинній глибині. Знак визначається за зміною
    signed-відстані D=x_line-x_H2O відносно обраного опорного розрізу.
    геометричне правило через модуль віддалі наведено нижче.

    Для ліній, які лежать ЛІВОРУЧ від H2O, тобто Ti I:
        якщо |x_line - x_H2O| стало більшим, лінія змістилась у фіолетову область,
        плазма піднімається, знак швидкості мінус.

    Для ліній, які лежать ПРАВОРУЧ від H2O, тобто Fe I і Ca I:
        якщо |x_line - x_H2O| стало більшим, лінія змістилась у червону область,
        плазма опускається, знак швидкості плюс.

    Формули:
        rho_i(L) = |x_i(L) - x_H2O(L)|
        d_rho_i(L) = rho_i(L) - rho_i(reference_cut)
        sign_i = -1 для ліній ліворуч від H2O, +1 для ліній праворуч від H2O
        d_lambda_i(L) = sign_i * d_rho_i(L)
        v_L = c * d_lambda_i(A) / lambda_0
    """
    selected_lines = selected_lines if selected_lines is not None else LINES
    keys = [line["key"] for line in selected_lines]
    output_dir = Path(output_dir)
    rows: List[dict] = []
    if summary is None or not len(summary):
        empty = pd.DataFrame()
        empty.to_csv(output_dir / "radial_velocity_by_line.csv", index=False, encoding="utf-8-sig")
        return empty

    summary = summary.copy()
    calib = calib.copy() if calib is not None else pd.DataFrame()
    meta = _line_meta_by_key()

    # Середній центр H2O після калібрування для кожного розрізу.
    h2o_by_cut: Dict[int, float] = {}
    if len(calib):
        for _, r in calib.iterrows():
            try:
                cut = int(r.get("cut"))
            except Exception:
                continue
            vals = []
            for col in ["h2o_n_after", "h2o_v_after"]:
                try:
                    v = float(r.get(col))
                    if np.isfinite(v):
                        vals.append(v)
                except Exception:
                    pass
            h2o_by_cut[cut] = float(np.mean(vals)) if vals else H2O_EXPECTED_MA

    # Спершу формуємо модуль віддалі rho = |line - H2O| для кожної лінії і розрізу.
    for _, r in summary.iterrows():
        try:
            cut = int(r.get("cut"))
        except Exception:
            continue

        line_key = str(r.get("line_key"))
        line_info = meta.get(line_key, {})
        if not line_info:
            continue

        try:
            x_center = float(r.get("x_center_for_velocity_mA"))
        except Exception:
            x_center = np.nan

        if not np.isfinite(x_center):
            # Сумісність зі старими summary-файлами: беремо середину між ядрами n і v.
            try:
                xcn_old = float(r.get("x_core_n_mA"))
                xcv_old = float(r.get("x_core_v_mA"))
                if np.isfinite(xcn_old) and np.isfinite(xcv_old):
                    x_center = 0.5 * (xcn_old + xcv_old)
            except Exception:
                pass
        if not np.isfinite(x_center):
            continue

        h2o_center = h2o_by_cut.get(cut, H2O_EXPECTED_MA)
        lambda_A = float(r.get("lambda_A", H_ALPHA_A + float(line_info.get("x0_mA", 0.0)) / 1000.0))

        signed_line_minus_h2o = float(x_center - h2o_center)
        abs_distance = abs(signed_line_minus_h2o)

        # Визначаємо, з якого боку від H2O лежить лінія.
        # Ti-лінії мають x0 < +1400 mA, Fe/Ca — x0 > +1400 mA.
        x0_mA = float(line_info.get("x0_mA", 0.0))
        if x0_mA < H2O_EXPECTED_MA:
            side = "left_of_H2O"
            velocity_sign_factor = -1.0
            sign_rule = "left: larger_abs_distance => blueshift => v_L_negative"
        else:
            side = "right_of_H2O"
            velocity_sign_factor = +1.0
            sign_rule = "right: larger_abs_distance => redshift => v_L_positive"

        rows.append({
            "cut": cut,
            "line_key": line_key,
            "line": r.get("line", line_info.get("label", line_key)),
            "lambda_A": lambda_A,
            "h2o_center_mA": h2o_center,
            "x_line_center_mA": x_center,
            "center_method": r.get("velocity_center_method", ""),
            "line_side_relative_to_H2O": side,
            "velocity_sign_factor": velocity_sign_factor,
            "velocity_sign_rule": sign_rule,
            "delta_line_minus_H2O_signed_mA": signed_line_minus_h2o,
            "distance_abs_line_H2O_mA": abs_distance,
        })

    vel = pd.DataFrame(rows)
    if not len(vel):
        vel.to_csv(output_dir / "radial_velocity_by_line.csv", index=False, encoding="utf-8-sig")
        return vel

    # Нуль-пункт: віддаль в обраному опорному розрізі для кожної лінії.
    ref_abs_values = {}
    for line_key in sorted(vel["line_key"].unique()):
        part = vel[(vel["cut"] == reference_cut) & (vel["line_key"] == line_key)]
        if len(part):
            ref_abs_values[line_key] = float(part.iloc[0]["distance_abs_line_H2O_mA"])

    out_rows = []
    for _, r in vel.iterrows():
        line_key = r["line_key"]
        ref_abs = ref_abs_values.get(line_key, np.nan)
        # Основна формула знака: D(L)-D(reference_cut), де D=x_line-x_H2O.
        ref_part = vel[(vel["cut"] == reference_cut) & (vel["line_key"] == line_key)]
        ref_signed = float(ref_part.iloc[0]["delta_line_minus_H2O_signed_mA"]) if len(ref_part) else np.nan
        if np.isfinite(ref_abs) and np.isfinite(ref_signed):
            delta_abs_mA = float(r["distance_abs_line_H2O_mA"] - ref_abs)
            doppler_delta_lambda_mA = float(r["delta_line_minus_H2O_signed_mA"] - ref_signed)
            v_km_s = C_LIGHT_KM_S * (doppler_delta_lambda_mA / 1000.0) / float(r["lambda_A"])
            v_abs_km_s = abs(v_km_s)
        else:
            delta_abs_mA = np.nan
            doppler_delta_lambda_mA = np.nan
            v_km_s = np.nan
            v_abs_km_s = np.nan

        motion = ""
        if np.isfinite(v_km_s):
            if v_km_s > 0:
                motion = "+ опускання / червоне зміщення / від спостерігача"
            elif v_km_s < 0:
                motion = "- підйом / фіолетове зміщення / до спостерігача"
            else:
                motion = "0"

        d = dict(r)
        d.update({
            "reference_cut": reference_cut,
            "reference_distance_abs_line_H2O_mA": ref_abs,
            "reference_D_signed_line_minus_H2O_mA": ref_signed,
            "delta_abs_distance_relative_to_reference_mA": delta_abs_mA,
            "doppler_delta_lambda_signed_mA": doppler_delta_lambda_mA,
            # Старі назви лишаємо для сумісності з таблицями та LaTeX.
            "delta_relative_to_reference_mA": doppler_delta_lambda_mA,
            "v_L_km_s": v_km_s,
            "v_L_abs_km_s": v_abs_km_s,
            "motion_interpretation": motion,
        })
        out_rows.append(d)

    result = pd.DataFrame(out_rows)
    result.to_csv(output_dir / "radial_velocity_by_line.csv", index=False, encoding="utf-8-sig")

    # Головна таблиця для Origin: Ti1, Fe1, Ca1 зі ЗНАКАМИ.
    table_rows = []
    abs_table_rows = []
    for cut in cuts:
        row = {"Номер розрізу": cut, **{key: "" for key in keys}}
        row_abs = {"Номер розрізу": cut, **{key: "" for key in keys}}
        part = result[result["cut"] == cut]
        for key in keys:
            vals = pd.to_numeric(part.loc[part["line_key"] == key, "v_L_km_s"], errors="coerce").dropna()
            vals_abs = pd.to_numeric(part.loc[part["line_key"] == key, "v_L_abs_km_s"], errors="coerce").dropna()
            if len(vals):
                row[key] = f"{vals.iloc[0]:.2f}"
            if len(vals_abs):
                row_abs[key] = f"{vals_abs.iloc[0]:.2f}"
        table_rows.append(row)
        abs_table_rows.append(row_abs)

    origin_v = pd.DataFrame(table_rows)
    origin_v_abs = pd.DataFrame(abs_table_rows)
    origin_v.to_csv(output_dir / "origin_velocity_table.csv", index=False, encoding="utf-8-sig")
    origin_v.to_csv(output_dir / "velocity_L_table.csv", index=False, encoding="utf-8-sig")
    origin_v_abs.to_csv(output_dir / "origin_velocity_abs_table.csv", index=False, encoding="utf-8-sig")

    with open(output_dir / "origin_velocity_table_with_units.csv", "w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(["Номер розрізу", *keys])
        w.writerow(["", *["vL(km/s)" for _ in keys]])
        for _, r in origin_v.iterrows():
            w.writerow([r["Номер розрізу"], *[r[k] for k in keys]])

    if plot_main and len(cuts) >= 2:
        plot_radial_velocity_table(output_dir, origin_v)
    generate_latex_velocity_report(output_dir, result, origin_v, reference_cut, selected_lines)
    return result


def plot_radial_velocity_table(output_dir: Path, table: pd.DataFrame) -> None:
    try:
        if table is None or not len(table):
            return
        plt.figure(figsize=(8, 5))
        x = pd.to_numeric(table["Номер розрізу"], errors="coerce")
        for idx, col in enumerate(c for c in table.columns if c != "Номер розрізу"):
            marker = ["s", "o", "^", "D", "v"][idx % 5]
            y = pd.to_numeric(table[col], errors="coerce")
            if y.notna().any():
                plt.plot(x, y, marker=marker, label=col)
        plt.axhline(0, color="black", linewidth=0.8)
        plt.xlabel("Номер розрізу")
        plt.ylabel(r"$v_L$, км/с")
        plt.title("Променеві швидкості")
        plt.grid(True, alpha=0.3)
        plt.legend()
        plt.tight_layout()
        plt.savefig(output_dir / "radial_velocity_vs_cut.png", dpi=180)
        plt.close()
    except Exception:
        pass


def generate_latex_velocity_report(output_dir: Path, velocity_detail: pd.DataFrame, velocity_table: pd.DataFrame, reference_cut: int = REFERENCE_VELOCITY_CUT, selected_lines=None) -> None:
    """LaTeX-фрагмент з уточненим методом швидкостей за профілем Стокса I."""
    selected_lines = selected_lines if selected_lines is not None else LINES
    keys = [line["key"] for line in selected_lines]
    output_dir = Path(output_dir)
    lines = []
    lines.append(r"% Автоматично створено програмою. Фрагмент для вставки в диплом.")
    lines.append(r"\section{Визначення променевих швидкостей}")
    lines.append("")
    lines.append(r"Променева швидкість визначалася за нерелятивістською формулою Доплера")
    lines.append(r"\begin{equation}")
    lines.append(r"v_L=c\frac{\Delta\lambda}{\lambda_0},")
    lines.append(r"\label{eq:doppler_velocity}")
    lines.append(r"\end{equation}")
    lines.append(r"де $c=300000~\mathrm{км/с}$, а $\lambda_0$ --- лабораторна довжина хвилі лінії.")
    lines.append("")
    lines.append(r"Положення сонячної лінії визначалося за усередненим профілем Стокса, а не за окремими профілями $I+V$ та $I-V$:")
    lines.append(r"\begin{equation}")
    lines.append(r"I(\lambda)=\frac{(I+V)+(I-V)}{2}=\frac{n+v}{2}.")
    lines.append(r"\label{eq:stokes_i_average}")
    lines.append(r"\end{equation}")
    lines.append(r"Для усередненого профілю будувався бісектор. Координатою лінії $x_i(L)$ вважалася середня точка бісектора на половинній глибині профілю. Такий вибір послаблює вплив зеєманівського розщеплення та частково зменшує невизначеність, пов'язану з асиметрією крил.")
    lines.append("")
    lines.append(r"Репером шкали довжин хвиль була телурична лінія $H_2O$. Для кожної сонячної лінії обчислювалася signed-відстань")
    lines.append(r"\begin{equation}")
    lines.append(r"D_i(L)=x_i(L)-x_{H_2O}(L).")
    lines.append(r"\label{eq:velocity_distance}")
    lines.append(r"\end{equation}")
    lines.append(rf"За умовний нуль відносних променевих швидкостей прийнято опорний розріз №{reference_cut}, обраний під час завантаження даних. Фізичну придатність цього розрізу як спокійної ділянки необхідно підтвердити за спостереженнями. Доплерівське зміщення визначається як")
    lines.append(r"\begin{equation}")
    lines.append(rf"\Delta\lambda_i(L)=D_i(L)-D_i({reference_cut}).")
    lines.append(r"\label{eq:velocity_relative_shift}")
    lines.append(r"\end{equation}")
    lines.append(r"У міліангстремах остаточна формула має вигляд")
    lines.append(r"\begin{equation}")
    lines.append(r"v_L(i,L)=300000\,\frac{\Delta\lambda_i(L)\,10^{-3}}{\lambda_{0,i}}.")
    lines.append(r"\label{eq:velocity_final}")
    lines.append(r"\end{equation}")
    lines.append(r"Знак перевірявся геометрично. Для Ti I, розташованої ліворуч від телуричної лінії, збільшення модуля віддалі означає зміщення в синю область і $v_L<0$ (підйом). Для Fe I та Ca I, розташованих праворуч, збільшення віддалі означає червоне зміщення і $v_L>0$ (опускання).")
    lines.append("")

    if velocity_table is not None and len(velocity_table):
        rows=[]
        for _,r in velocity_table.iterrows():
            rows.append([r.get("Номер розрізу",""), *[r.get(key, "") for key in keys]])
        lines.append(_latex_table(["Розріз", *[line["label"] for line in selected_lines]], rows,
                                  r"Променеві швидкості $v_L$, км/с, визначені за бісектором Стокса $I$ на половинній глибині.",
                                  "tab:radial_velocity_results"))
        lines.append("")

    if velocity_detail is not None and len(velocity_detail):
        rows=[]
        for _,r in velocity_detail.iterrows():
            if str(r.get("line_key")) not in keys:
                continue
            rows.append([int(r.get("cut")),r.get("line_key",""),
                         _fmt_tex_num(r.get("x_line_center_mA"),3),
                         _fmt_tex_num(r.get("delta_line_minus_H2O_signed_mA"),3),
                         _fmt_tex_num(r.get("doppler_delta_lambda_signed_mA"),3),
                         _fmt_tex_num(r.get("v_L_km_s"),3)])
        lines.append(_latex_table(["Розріз","Лінія",r"$x_i$, m\AA",r"$D_i$, m\AA",r"$\Delta\lambda_i$, m\AA",r"$v_L$, км/с"], rows,
                                  r"Проміжні величини уточненого визначення променевих швидкостей.",
                                  "tab:radial_velocity_detail"))

    insert_text="\n".join(lines)+"\n"
    full_text="\n".join([
        r"\documentclass[14pt,a4paper]{extarticle}",
        r"\usepackage[utf8]{inputenc}",r"\usepackage[T2A]{fontenc}",
        r"\usepackage[ukrainian]{babel}",r"\usepackage{amsmath,amssymb}",
        r"\usepackage{geometry}",r"\geometry{left=2.54cm,right=1.27cm,top=2cm,bottom=2cm}",
        r"\begin{document}",insert_text,r"\end{document}",""])
    (output_dir/"velocity_calculations_insert.tex").write_text(insert_text,encoding="utf-8")
    (output_dir/"velocity_calculations_full.tex").write_text(full_text,encoding="utf-8")
    mag_insert=output_dir/"calculations_insert.tex"
    if mag_insert.exists():
        combined=mag_insert.read_text(encoding="utf-8")+"\n\n"+insert_text
        (output_dir/"calculations_with_velocity_insert.tex").write_text(combined,encoding="utf-8")
        combined_full="\n".join([
            r"\documentclass[14pt,a4paper]{extarticle}",r"\usepackage[utf8]{inputenc}",
            r"\usepackage[T2A]{fontenc}",r"\usepackage[ukrainian]{babel}",
            r"\usepackage{amsmath,amssymb}",r"\usepackage{geometry}",
            r"\geometry{left=2.54cm,right=1.27cm,top=2cm,bottom=2cm}",
            r"\begin{document}",combined,r"\end{document}",""])
        (output_dir/"calculations_with_velocity_full.tex").write_text(combined_full,encoding="utf-8")


def run_processing(
    input_dir: Path,
    output_dir: Path,
    cuts: List[int],
    manual_corrections_file: Optional[Path] = None,
    progress_callback=None,
    reference_cut: Optional[int] = REFERENCE_VELOCITY_CUT,
    selected_line_keys=None,
    halpha_diagnostic=True,
    L_step_Mm=1.0,
    L_zero_cut=0.0,
    stokes_mapping="unknown",
    plot_main=True,
    plot_diagnostics=True,
) -> dict:
    selected_lines = select_magnetic_lines(
        selected_line_keys if selected_line_keys is not None else DEFAULT_MAGNETIC_LINES)
    if stokes_mapping not in ("unknown", "n_plus", "v_plus"):
        raise ValueError("Невідома відповідність поляризацій n/v до I±V")
    if not (np.isfinite(float(L_step_Mm)) and float(L_step_Mm) > 0
            and np.isfinite(float(L_zero_cut))):
        raise ValueError("Координата L має використовувати додатний крок у мегаметрах")
    # Store the exact method and parameters used, so later exporting doesn't
    # silently mix a new line catalogue with old result files.
    import json
    from spectral_lines import REFERENCE_LINES
    with (Path(output_dir).parent / "processing_selection.json").open("w", encoding="utf-8") as f:
        json.dump({"magnetic_lines": selected_lines, "reference_lines":REFERENCE_LINES,
                   "halpha_diagnostic": bool(halpha_diagnostic),
                   "L_step_Mm":float(L_step_Mm), "L_zero_cut":float(L_zero_cut),
                   "stokes_mapping": stokes_mapping,
                   "plot_main": bool(plot_main),
                   "plot_diagnostics": bool(plot_diagnostics),
                   "notes": ["Line offsets x0_mA are measured offsets in the table of 25.09.2026; lambda_A is independent laboratory wavelength.",
                             "H-alpha is emission diagnostic only; H2O is wavelength calibration reference.",
                             "n/v mapping is required before physical Stokes V and its sign can be asserted."]}, f, ensure_ascii=False, indent=2)
    if output_dir.exists():
        shutil.rmtree(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(Path(output_dir).parent / "processing_selection.json",
                    Path(output_dir) / "processing_selection.json")

    manual = load_manual_corrections(manual_corrections_file)
    all_results: List[dict] = []
    all_calib: List[dict] = []
    all_logs: List[str] = []

    for i, cut in enumerate(cuts):
        results, calib, logs = process_cut(cut, manual, input_dir, output_dir, selected_lines, halpha_diagnostic, plot_diagnostics)
        all_results.extend(results)
        all_calib.append(calib)
        all_logs.extend(logs)
        all_logs.append("")
        plt.close("all")
        if progress_callback:
            progress_callback(i + 1, len(cuts), f"Оброблено розріз {cut}")

    summary = pd.DataFrame(all_results)
    if len(summary):
        summary.to_csv(output_dir / "summary_B_by_line.csv", index=False, encoding="utf-8-sig")
    else:
        pd.DataFrame().to_csv(output_dir / "summary_B_by_line.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(all_calib).to_csv(output_dir / "calibration_summary.csv", index=False, encoding="utf-8-sig")
    write_origin_tables(output_dir, summary, cuts, selected_lines)

    # LaTeX-файли з формулами та таблицями розрахунків для вставки в диплом.
    try:
        generate_latex_calculation_report(output_dir, summary, pd.DataFrame(all_calib), cuts, selected_lines)
    except Exception as exc:
        all_logs.append(f"[warning] Не вдалося створити LaTeX-звіт: {exc}")

    # Не вибираємо нульову точку автоматично з довільного спектра.
    calibrated_cuts = {
        int(c["cut"]) for c in all_calib if c.get("status") == "ok"
    }
    if reference_cut is None:
        all_logs.append("[info] Відносні променеві швидкості: опорний розріз не обрано.")
    elif reference_cut not in cuts or reference_cut not in calibrated_cuts:
        all_logs.append(
            f"[warning] Відносні променеві швидкості не обчислювалися: "
            f"опорний розріз {reference_cut} відсутній або не відкалібрований."
        )
    else:
        try:
            compute_radial_velocity_outputs(
                output_dir, summary, pd.DataFrame(all_calib), cuts, reference_cut, selected_lines, plot_main
            )
            # Historical explanatory diagram refers to the fixed Ti/Fe/Ca set only.
            if plot_diagnostics and [line["key"] for line in selected_lines] == DEFAULT_MAGNETIC_LINES:
                plot_velocity_sign_scheme(output_dir)
            all_logs.append(f"[info] Опорний розріз для відносних швидкостей: {reference_cut}")
        except Exception as exc:
            all_logs.append(f"[warning] Не вдалося розрахувати променеві швидкості: {exc}")

    # This catalogue is a scientific table, not an optional plot.
    try:
        line_fields = ['key', 'label', 'element', 'multiplet', 'lambda_A',
                       'excitation_eV', 'g_eff', 'x0_mA', 'C', 'hW_km', 'hC_km']
        pd.DataFrame(selected_lines)[line_fields].to_csv(
            output_dir / 'article_selected_spectral_lines.csv',
            index=False, encoding='utf-8-sig')
    except Exception as exc:
        all_logs.append(f"[warning] Не вдалося записати параметри спектральних ліній: {exc}")

    # Графіки Bc і BW для швидкої перевірки.
    if plot_main and len(cuts) >= 2:
        try:
            bc = pd.read_csv(output_dir / "origin_Bc_table.csv")
            bw = pd.read_csv(output_dir / "origin_BW_table.csv")
            plot_B_table(output_dir, bc, "Bc", "Bc_vs_cut.png")
            plot_B_table(output_dir, bw, "BW", "BW_vs_cut.png")
        except Exception:
            pass

    # Article-like figures and research tables; plots are derived from this
    # run only and must never assume the original article's reported numbers.
    if plot_main:
        try:
            from article_figures import create_article_figures
            create_article_figures(output_dir, cuts, selected_lines, halpha_diagnostic,
                                   float(L_step_Mm), float(L_zero_cut), stokes_mapping)
        except Exception as exc:
            all_logs.append(f"[warning] Не вдалося побудувати основні графіки: {exc}")

    template_rows = []
    for c in all_calib:
        template_rows.append({
            "cut": c.get("cut"),
            "n_h2o_raw": "",
            "v_h2o_raw": "",
            "n_extra_x_mA": 0,
            "v_extra_x_mA": 0,
            "comment": "за потреби вкажіть вручну H2O raw; додатковий extra_x: + вправо, - вліво",
        })
    write_manual_template(template_rows, output_dir / "manual_x_corrections_template.csv")

    with open(output_dir / "run_log.txt", "w", encoding="utf-8") as f:
        f.write("\n".join(all_logs))

    return {
        "all_results": all_results,
        "all_calib": all_calib,
        "all_logs": all_logs,
        "output_dir": output_dir,
        "cuts": cuts,
    }


def main() -> None:
    result = run_processing(BASE_DIR, OUT_DIR, CUTS)
    print("Готово.")
    print(f"Повні результати: {result['output_dir']}")
    print(f"Головна CSV для Origin (Bc): {result['output_dir'] / 'origin_B_table.csv'}")
    print(f"Окремо Bc: {result['output_dir'] / 'origin_Bc_table.csv'}")
    print(f"Окремо BW: {result['output_dir'] / 'origin_BW_table.csv'}")
    print(f"Діагностика калібровки: {result['output_dir'] / 'calibration_summary.csv'}")
    print(f"Лог: {result['output_dir'] / 'run_log.txt'}")


if __name__ == "__main__":
    main()
