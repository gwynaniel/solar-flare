# -*- coding: utf-8 -*-
"""Solar Flare desktop launcher: native window only, no browser fallback.

This file intentionally does not modify app.py, the templates, scripts or runs.
Run from run_app.pyw or via the desktop shortcut. All errors are logged.
"""
from __future__ import annotations

import datetime
import inspect
import logging
import os
from pathlib import Path
import sys
import threading
import traceback
import urllib.request

ROOT = Path(__file__).resolve().parent
os.chdir(ROOT)
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
LOG = ROOT / 'solar_flare_startup.log'
try:
    with LOG.open('a', encoding='utf-8'):
        pass
except OSError:
    import tempfile
    LOG = Path(tempfile.gettempdir()) / 'solar_flare_startup.log'


def _write(message):
    stamp = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
    try:
        with LOG.open('a', encoding='utf-8') as stream:
            stream.write(f'[{stamp}] {message}\n')
    except OSError:
        pass
    if getattr(sys, 'stdout', None) is not None:
        print(message, flush=True)


def _show_error(message):
    _write('ERROR:\n' + message)
    try:
        import tkinter as tk
        from tkinter import messagebox
        master = tk.Tk()
        master.withdraw()
        master.attributes('-topmost', True)
        if 'No module named' in message and ('webview' in message or 'flask' in message):
            hint = ('\n\nБракує бібліотеки Python. Можна встановити залежності '
                    'командою: py -m pip install -r requirements.txt')
        else:
            hint = ''
        messagebox.showerror(
            'Solar Flare — помилка запуску',
            'Не вдалося відкрити вікно Solar Flare.\n'
            'Браузер автоматично НЕ відкриватиметься.\n\n'
            'Журнал: ' + str(LOG) + hint + '\n\n' + message[-650:],
            parent=master,
        )
        master.destroy()
    except Exception:
        pass


def _open_native_window(url):
    import webview

    try:
        webview.settings['ALLOW_DOWNLOADS'] = True
    except (AttributeError, KeyError, TypeError):
        _write('Ця версія pywebview не дозволяє налаштувати ALLOW_DOWNLOADS.')

    class NativeExportDialogs:
        def choose_export_directory(self):
            try:
                file_dialog = getattr(webview, 'FileDialog', None)
                folder_type = (file_dialog.FOLDER if file_dialog is not None
                               else webview.FOLDER_DIALOG)
                selection = window.create_file_dialog(folder_type, allow_multiple=False)
                return str(selection[0]) if selection else ''
            except Exception:
                _write('Помилка вибору папки експорту:\n' + traceback.format_exc())
                return ''

    window = webview.create_window(
        title='Solar Flare Processor',
        url=url,
        width=1280,
        height=820,
        resizable=True,
        js_api=NativeExportDialogs(),
    )

    # Pass the icon only if this pywebview version explicitly supports it.
    # For older versions the Windows shortcut still displays icon.ico.
    kwargs = {}
    try:
        if 'icon' in inspect.signature(webview.start).parameters:
            icon_path = ROOT / 'icon.ico'
            if icon_path.is_file():
                kwargs['icon'] = str(icon_path)
    except (TypeError, ValueError):
        pass
    _write('Відкриваю окреме вікно pywebview.')
    webview.start(**kwargs)


def main():
    _write('=== Solar Flare desktop; Python ' + sys.version.replace('\n', ' ') + ' ===')
    server = None
    try:
        from app import app as flask_app
        from werkzeug.serving import make_server
        handler = logging.FileHandler(LOG, encoding='utf-8')
        handler.setLevel(logging.ERROR)
        flask_app.logger.addHandler(handler)

        # Use free localhost port, not a hard-coded or potentially occupied port.
        server = make_server('127.0.0.1', 0, flask_app, threaded=True)
        address = f'http://127.0.0.1:{server.server_port}/'
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        with urllib.request.urlopen(address, timeout=12) as resp:
            if resp.status != 200:
                raise RuntimeError(f'Локальна сторінка повернула HTTP {resp.status}')
        _write('Локальний сервер готовий: ' + address)
        _open_native_window(address)
        _write('Вікно закрито.')
        return 0
    except Exception:
        _show_error(traceback.format_exc())
        return 1
    finally:
        if server is not None:
            try:
                server.shutdown()
                server.server_close()
            except Exception:
                pass


if __name__ == '__main__':
    raise SystemExit(main())
