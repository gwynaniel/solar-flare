# Solar Flare Processor

Веб-інтерфейс і Python-обробник для спектральних DAT-файлів сонячного спалаху в лініях **Ti I 6554.223**, **Fe I 6569.214** і **Ca I 6572.779**.

Ця версія враховує зауваження щодо методики:

1. **Початкова прив'язка виконується за телуричною H2O-лінією** на `+1400 mA` від H-alpha. Лінії `n` і `v` суміщуються за **нижніми половинками** цієї H2O-лінії.
2. **Ураховується знак магнітного поля**: якщо профіль `v` зміщений лівіше від `n`, то `B > 0`; якщо правіше — `B < 0`.
3. Додано нормалізацію континууму по Y: профіль ділиться на лінійну верхню обвідну, тобто виконується аналог ручного `Y-scale` / «повороту» профілю, щоб лівий і правий краї були близько 1.
4. Рахуються два параметри:
   - `Bc` — поле за розщепленням ядер / “носиків” спектральних ліній;
   - `BW` — поле за середнім розщепленням бі-секторів профілів.

Головний файл для Origin:

```text
origin_B_table.csv
```

За замовчуванням він містить **Bc(Gs)**, бо саме цей параметр відповідає графіку `Bc(G)`.

Окремо створюються:

```text
origin_Bc_table.csv
origin_BW_table.csv
summary_B_by_line.csv
calibration_summary.csv
continuum_normalization_info.csv
```

---

## Встановлення

```bash
pip install -r requirements.txt
```

Якщо `pip` не працює:

```bash
python -m pip install -r requirements.txt
```

---

## Запуск веб-інтерфейсу

```bash
python app.py
```

Потім відкрий у браузері:

```text
http://127.0.0.1:5001
```

---

## Назви DAT-файлів

Файли мають називатися так:

```text
s4n.dat
s4v.dat
s6n.dat
s6v.dat
...
s20n.dat
s20v.dat
```

---

## Ручні поправки

Після запуску програма створює шаблон:

```text
manual_x_corrections_template.csv
```

Його можна скопіювати як:

```text
manual_x_corrections.csv
```

Колонки:

```csv
cut,n_h2o_raw,v_h2o_raw,n_extra_x_mA,v_extra_x_mA,comment
```

- `n_h2o_raw`, `v_h2o_raw` — вручну задані raw-положення H2O, якщо автоматично лінія знайшлася не там.
- `n_extra_x_mA`, `v_extra_x_mA` — додатковий зсув уже після H2O-калібровки. Додатне значення рухає профіль вправо, від'ємне — вліво.

---

## Запуск без веб-інтерфейсу

Поклади DAT-файли поруч зі скриптом і запусти:

```bash
python solar_flare_manual_control_final.py
```

Результати будуть у папці:

```text
results_bisectors/
```

---

## Основні вихідні файли

```text
results_bisectors/
├── origin_B_table.csv       # головна таблиця Bc для Origin
├── origin_Bc_table.csv      # Bc за ядрами / носиками
├── origin_BW_table.csv      # BW за бі-секторами
├── summary_B_by_line.csv    # повна таблиця для всіх ліній
├── calibration_summary.csv
continuum_normalization_info.csv  # діагностика H2O-калібровки
├── Bc_vs_cut.png
├── BW_vs_cut.png
└── slice_XX/
    ├── sXXn_calibrated_full.dat
    ├── sXXv_calibrated_full.dat
    ├── calibrated_profiles_full.png
    ├── h2o_after_calibration.png
    ├── halpha_after_calibration.png
    ├── continuum_normalization_info.csv
    └── DAT_lines_and_bisectors/
```

Усі `.dat` зберігаються **без заголовків**, тому відкриваються в Profile Manipulator.

---

## Формули

Знак задається так:

```text
dx = x_n - x_v
```

Тому:

```text
v лівіше n  => dx > 0 => B > 0
v правіше n => dx < 0 => B < 0
```

Магнітне поле:

```text
B(Gs) = 10 * C * dx(mA)
```

де `C` — коефіцієнт з таблиці для відповідної спектральної лінії.
