# -*- coding: utf-8 -*-
"""Launcher repair: keep the app and all processing files untouched."""
from pathlib import Path
import sys
import traceback

APP_DIR = Path(__file__).resolve().parent
if str(APP_DIR) not in sys.path:
    sys.path.insert(0, str(APP_DIR))

try:
    from launch_solar_flare import main
    sys.exit(main())
except Exception:
    problem = traceback.format_exc()
    log_path = APP_DIR / "solar_flare_startup.log"
    try:
        with log_path.open("a", encoding="utf-8") as log:
            log.write("\n=== Помилка запуску run_app.pyw ===\n" + problem + "\n")
    except Exception:
        pass
    try:
        import tkinter as tk
        from tkinter import messagebox
        window = tk.Tk()
        window.withdraw()
        window.attributes("-topmost", True)
        messagebox.showerror("Solar Flare: запуск", "Помилка запуску. Перевір файл solar_flare_startup.log у папці програми.\n\n" + problem[-650:])
        window.destroy()
    except Exception:
        pass
    sys.exit(1)
