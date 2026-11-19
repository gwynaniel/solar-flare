# -*- coding: utf-8 -*-
"""Ukrainian display/export labels for scientific CSV output.

The calculations and source CSVs are intentionally NOT changed. The labels are
only used in the UI and in optional, user-selected human-readable exports.
"""
from collections import OrderedDict
from pathlib import Path

# Original basename -> (visible label, short explanation, exported basename)
TABLE_SPECS = OrderedDict([
    ("article_selected_spectral_lines.csv", (
        "Обрані спектральні лінії та їхні фізичні параметри",
        "Довжини хвиль, EP, g_eff, табличні зсуви, C та висоти формування",
        "Вибрані_спектральні_лінії_та_константи.csv")),
    ("article_Halpha_emission_by_L.csv", (
        "Емісія Hα вздовж щілини",
        "Відносна інтенсивність центру лінії I0/Icont проти L",
        "Емісія_Halpha_за_координатою_L.csv")),
    ("article_Bc_by_L.csv", (
        "Поле Bc за координатою L",
        "Порівняння вибраних ліній за розрізами вздовж щілини",
        "Магнітне_поле_Bc_за_координатою_L.csv")),
    ("article_Bc_BW_pairs.csv", (
        "Пари Bc і BW для кореляційного аналізу",
        "Тільки точки з двома коректно обчисленими значеннями",
        "Пари_Bc_BW_за_розрізами.csv")),
    ("article_Bc_BW_correlation.csv", (
        "Кореляція Bc і BW — статистика",
        "Коефіцієнт Пірсона і параметри регресії цього запуску",
        "Кореляція_Bc_BW_статистика.csv")),
    ("halpha_emission.csv", (
        "Інтенсивність Hα — окремий розріз",
        "Нормована інтенсивність центру Hα для поточного розрізу",
        "Емісія_Halpha_розріз.csv")),
    ("origin_B_table.csv", (
        "Магнітне поле Bc — основна таблиця для Origin",
        "Поле за зміщенням ядер ліній, по розрізах (Гс)",
        "Магнітне_поле_Bc_для_Origin.csv")),
    ("origin_Bc_table.csv", (
        "Магнітне поле Bc — окрема зведена таблиця",
        "Ті самі значення Bc, окремий файл (Гс)",
        "Магнітне_поле_Bc_зведення.csv")),
    ("origin_BW_table.csv", (
        "Магнітне поле BW — за бісекторами",
        "Поле за середнім розщепленням бісекторів (Гс)",
        "Магнітне_поле_BW_за_бісекторами.csv")),
    ("origin_B_table_with_units.csv", (
        "Магнітне поле Bc — із рядком одиниць",
        "Варіант для Origin із додатковим рядком одиниць",
        "Магнітне_поле_Bc_з_одиницями.csv")),
    ("summary_B_by_line.csv", (
        "Магнітне поле — деталі за спектральними лініями",
        "Bc, BW, координати ядер, зміщення, статуси обчислень",
        "Магнітне_поле_деталі_за_лініями.csv")),
    ("origin_velocity_table.csv", (
        "Променеві швидкості — зведення для Origin",
        "Відносні швидкості за опорним розрізом (км/с)",
        "Променеві_швидкості_для_Origin.csv")),
    ("velocity_L_table.csv", (
        "Променеві швидкості — альтернативна таблиця",
        "Таблиця vL за розрізами (км/с)",
        "Променеві_швидкості_vL_за_розрізами.csv")),
    ("origin_velocity_abs_table.csv", (
        "Модулі променевих швидкостей",
        "Абсолютні значення розрахованих відносних швидкостей (км/с)",
        "Модулі_променевих_швидкостей.csv")),
    ("origin_velocity_table_with_units.csv", (
        "Променеві швидкості — із рядком одиниць",
        "Формат із додатковим рядком одиниць (км/с)",
        "Променеві_швидкості_з_одиницями.csv")),
    ("radial_velocity_by_line.csv", (
        "Променеві швидкості — деталі за спектральними лініями",
        "Положення ліній, відлік від H₂O, доплерівські зміщення",
        "Променеві_швидкості_деталі_за_лініями.csv")),
    ("calibration_summary.csv", (
        "Калібрування — зведення всіх розрізів",
        "Вирівнювання спектрів n/v, H₂O та нормалізація континууму",
        "Калібрування_усіх_розрізів.csv")),
    ("line_summary.csv", (
        "Спектральні лінії — результати конкретних розрізів",
        "Параметри ліній, магнітне поле, положення профілів",
        "Результати_спектральних_ліній.csv")),
    ("calibration_info.csv", (
        "Калібрування — для конкретних розрізів",
        "Параметри вирівнювання H₂O і континууму окремо",
        "Параметри_калібрування.csv")),
    ("continuum_normalization_info.csv", (
        "Континуум — нормалізація за розрізами",
        "Рівні континууму до та після корекції для n і v",
        "Нормалізація_континууму.csv")),
    ("manual_x_corrections_template.csv", (
        "Шаблон ручних поправок до координати X",
        "Форма для ручних поправок, не готові вимірювання",
        "Шаблон_ручних_поправок_X.csv")),
])

HEADERS = {
    "L_Mm": "Координата L (Мм)",
    "I0_over_Icont": "Інтенсивність Hα у центрі I0/Icont",
    "I0_over_Icont_n": "Інтенсивність центру Hα у поляризації n",
    "I0_over_Icont_v": "Інтенсивність центру Hα у поляризації v",
    "lambda_A": "Лабораторна довжина хвилі (Å)",
    "x0_mA": "Табличний зсув від Hα (мÅ)",
    "excitation_eV": "Потенціал збудження EP (еВ)",
    "g_eff": "Ефективний фактор Ланде",
    "hW_km": "Висота формування всієї лінії hW (км)",
    "hC_km": "Висота формування ядра hC (км)",
    "n_paired_measurements": "Кількість пар Bc/BW",
    "pearson_r": "Коефіцієнт кореляції Пірсона",
    "linear_fit_Bc_vs_BW_slope": "Нахил апроксимації Bc(BW)",
    "linear_fit_intercept_G": "Вільний член апроксимації (Гс)",
    "offset_from_line_centre_mA": "Зміщення від центра спектральної лінії (мÅ)",
    "Stokes_I_normalized": "Нормована інтенсивність Стокса I",
    "Stokes_V_normalized": "Нормована кругова поляризація Стокса V",
    "dI_dlambda_per_A": "Похідна інтенсивності за довжиною хвилі (Å⁻¹)",
    "scaled_gradient_for_shape_comparison": "Масштабована похідна dI/dλ для порівняння форми",
    "coordinate_mA": "Координата центру Hα (мÅ)",
    "continuum_normalized": "Інтенсивності нормовано на континуум",
    "Номер розрізу": "Номер розрізу",
    "cut": "Номер розрізу",
    "status": "Стан обробки",
    "n_file": "Вхідний файл n",
    "v_file": "Вхідний файл v",
    "line_key": "Код спектральної лінії",
    "line": "Спектральна лінія",
    "element": "Позначення елемента",
    "C": "Коефіцієнт C (у формулі поля)",
    "lambda_A": "Довжина хвилі лінії (Å)",
    "x_core_n_mA": "Центр ядра n (мÅ)",
    "x_core_v_mA": "Центр ядра v (мÅ)",
    "dx_c_signed_mA__xn_minus_xv_full_separation": "Зсув ядер n − v (мÅ)",
    "delta_lambda_c_mA_used_in_formula": "Півзсув ядер у формулі Bc (мÅ)",
    "B_c_G": "Магнітне поле Bc (Гс)",
    "polarity_from_Bc": "Знак поля за Bc",
    "status_Bc": "Стан обчислення Bc",
    "dx_W_signed_mA__xn_minus_xv_full_separation": "Зсув бісекторів n − v (мÅ)",
    "delta_lambda_W_mA_used_in_formula": "Півзсув бісекторів у формулі BW (мÅ)",
    "B_W_G": "Магнітне поле BW (Гс)",
    "status_BW": "Стан обчислення BW",
    "n_bisector_levels": "Кількість рівнів бісекторів",
    "x_center_for_velocity_mA": "Центр лінії для швидкості (мÅ)",
    "velocity_center_method": "Метод визначення центра лінії",
    "velocity_bisector_status": "Стан бісектора для швидкості",
    "velocity_half_depth_fraction": "Частка глибини для вимірювання швидкості",
    "velocity_x_left_halfdepth_mA": "Ліва точка на половині глибини (мÅ)",
    "velocity_x_right_halfdepth_mA": "Права точка на половині глибини (мÅ)",
    "h2o_center_mA": "Центр H₂O (мÅ)",
    "x_line_center_mA": "Центр спектральної лінії (мÅ)",
    "center_method": "Метод визначення центра",
    "line_side_relative_to_H2O": "Розташування лінії відносно H₂O",
    "velocity_sign_factor": "Коефіцієнт знака швидкості",
    "velocity_sign_rule": "Правило знака швидкості",
    "delta_line_minus_H2O_signed_mA": "Зміщення лінії відносно H₂O зі знаком (мÅ)",
    "distance_abs_line_H2O_mA": "Відстань лінії від H₂O за модулем (мÅ)",
    "reference_cut": "Номер опорного розрізу",
    "reference_distance_abs_line_H2O_mA": "Відстань від H₂O в опорному розрізі (мÅ)",
    "reference_D_signed_line_minus_H2O_mA": "Зміщення лінії від H₂O в опорному розрізі (мÅ)",
    "delta_abs_distance_relative_to_reference_mA": "Різниця відстаней від H₂O відносно опорного розрізу (мÅ)",
    "doppler_delta_lambda_signed_mA": "Доплерівське зміщення довжини хвилі (мÅ)",
    "delta_relative_to_reference_mA": "Зміщення відносно опорного розрізу (мÅ)",
    "v_L_km_s": "Відносна променева швидкість vL (км/с)",
    "v_L_abs_km_s": "Модуль променевої швидкості (км/с)",
    "motion_interpretation": "Інтерпретація напрямку руху",
    "halpha_n_raw_guess": "Hα n: початкова оцінка положення (мÅ)",
    "halpha_v_raw_guess": "Hα v: початкова оцінка положення (мÅ)",
    "halpha_info_n": "Hα n: спосіб пошуку",
    "halpha_info_v": "Hα v: спосіб пошуку",
    "h2o_n_raw_auto_bottom_half": "H₂O n: автоматично знайдений центр (мÅ)",
    "h2o_v_raw_auto_bottom_half": "H₂O v: автоматично знайдений центр (мÅ)",
    "h2o_n_raw_used": "H₂O n: центр, використаний у калібруванні (мÅ)",
    "h2o_v_raw_used": "H₂O v: центр, використаний у калібруванні (мÅ)",
    "x_shift_n_H2O_to_1400": "n: зсув для прив'язки H₂O до 1400 мÅ",
    "x_shift_v_H2O_to_1400": "v: зсув для прив'язки H₂O до 1400 мÅ",
    "h2o_fine_shift_applied_to_n": "n: тонкий додатковий зсув за H₂O (мÅ)",
    "h2o_fine_score": "Оцінка якості тонкого суміщення H₂O",
    "manual_n_extra_x_mA": "n: ручна поправка X (мÅ)",
    "manual_v_extra_x_mA": "v: ручна поправка X (мÅ)",
    "h2o_n_after": "H₂O n: центр після калібрування (мÅ)",
    "h2o_v_after": "H₂O v: центр після калібрування (мÅ)",
    "h2o_after_difference_n_minus_v": "H₂O: різниця n − v після калібрування (мÅ)",
    "y_n_scale_to_v": "n: масштаб інтенсивності до v",
    "y_n_shift_to_v": "n: зсув інтенсивності до v",
    "h2o_n_depth": "Глибина H₂O в n",
    "h2o_v_depth": "Глибина H₂O в v",
    "polarization": "Поляризація (n/v)",
    "applied": "Нормалізацію застосовано",
    "continuum_poly_degree": "Степінь полінома континууму",
    "continuum_poly_c0": "Континуум: коефіцієнт c0",
    "continuum_poly_c1": "Континуум: коефіцієнт c1",
    "left_level_before": "Континуум зліва до корекції",
    "right_level_before": "Континуум справа до корекції",
    "left_level_after": "Континуум зліва після корекції",
    "right_level_after": "Континуум справа після корекції",
    "n_continuum_points": "Кількість точок континууму",
    "n_h2o_raw": "H₂O n: ручний центр (мÅ)",
    "v_h2o_raw": "H₂O v: ручний центр (мÅ)",
    "n_extra_x_mA": "n: додаткова поправка X (мÅ)",
    "v_extra_x_mA": "v: додаткова поправка X (мÅ)",
    "comment": "Примітка",
    "level_index": "Номер рівня бісектора",
    "fraction_of_depth": "Частка глибини лінії",
    "x_n_bisector_mA": "Положення бісектора n (мÅ)",
    "x_v_bisector_mA": "Положення бісектора v (мÅ)",
    "dx_signed_mA__xn_minus_xv": "Різниця бісекторів n − v (мÅ)",
}

_CONTINUUM_SUFFIXES = {
    "applied": "нормалізацію застосовано",
    "continuum_poly_degree": "степінь полінома континууму",
    "continuum_poly_c0": "коефіцієнт полінома c0",
    "continuum_poly_c1": "коефіцієнт полінома c1",
    "left_level_before": "континуум зліва до корекції",
    "right_level_before": "континуум справа до корекції",
    "left_level_after": "континуум зліва після корекції",
    "right_level_after": "континуум справа після корекції",
    "n_continuum_points": "кількість точок континууму",
}


def friendly_column_label(key: str, source_name: str = "") -> str:
    """Human-readable title with appropriate physical units; values stay untouched."""
    key = str(key)
    if key in ("Ti1", "Ti2", "TiII", "Fe1", "Ca1"):
        spec = {"Ti1": "Ti I 6554.223 Å", "Ti2": "Ti I 6556.062 Å",
                "TiII": "Ti II 6559.576 Å", "Fe1": "Fe I 6569.214 Å", "Ca1": "Ca I 6572.779 Å"}[key]
        name = Path(source_name).name
        if "velocity" in name or name == "velocity_L_table.csv":
            quantity = "|vL| (км/с)" if "_abs_" in name else "vL (км/с)"
        else:
            quantity = "BW (Гс)" if "BW" in name else "Bc (Гс)"
        return f"{spec} — {quantity}"
    if key in HEADERS:
        return HEADERS[key]
    for prefix in ("n_", "v_"):
        if key.startswith(prefix + "continuum_"):
            suffix = key[len(prefix + "continuum_"):]
            if suffix in _CONTINUUM_SUFFIXES:
                return f"{prefix[0]}: {_CONTINUUM_SUFFIXES[suffix]}"
    return key.replace("_", " ")


def table_spec(name: str):
    basename = Path(name).name
    if basename.startswith("article_Stokes_V_dIdlambda_") and basename.endswith(".csv"):
        code = basename[len("article_Stokes_V_dIdlambda_"):-4]
        title = {"Ti1": "Ti I 6554.223 Å", "Ti2": "Ti I 6556.062 Å",
                 "TiII": "Ti II 6559.576 Å", "Fe1": "Fe I 6569.214 Å",
                 "Ca1": "Ca I 6572.779 Å"}.get(code, code)
        return (f"Стокс V і похідна інтенсивності — {title}",
                "Профіль Stokes V, dI/dλ і апроксимація для порівняння форми",
                f"Стокс_V_похідна_інтенсивності_{code}.csv")
    return TABLE_SPECS.get(basename, (
        Path(name).stem.replace('_', ' '), "Додаткова таблиця CSV", basename
    ))
