# -*- coding: utf-8 -*-
"""Updated solar spectral-line catalogue supplied 25.09.2026.

x0_mA: observed relative offset in the supplied table (not forced to the
laboratory wavelength difference); lambda_A: exact laboratory wavelength.
These are separate quantities and MUST NOT be substituted for one another.
"""
from collections import OrderedDict

# Magnetic-sensitive METAL lines. Each may be independently selected.
LINE_CATALOG = OrderedDict([
    ("Ti1", dict(key="Ti1", label="Ti I 6554.223 Å", element="Ti I", multiplet="102", lambda_A=6554.223,
                 excitation_eV=1.44, g_eff=1.083, x0_mA=-8410.0, C=4.60, hW_km=148, hC_km=291,
                 window=(-8750.0, -8070.0))),
    ("Ti2", dict(key="Ti2", label="Ti I 6556.062 Å", element="Ti I", multiplet="102", lambda_A=6556.062,
                 excitation_eV=1.44, g_eff=1.250, x0_mA=-6600.0, C=3.99, hW_km=148, hC_km=305,
                 window=(-6930.0, -6260.0))),
    ("TiII", dict(key="TiII", label="Ti II 6559.576 Å", element="Ti II", multiplet="91", lambda_A=6559.576,
                  excitation_eV=2.05, g_eff=0.833, x0_mA=-3160.0, C=5.97, hW_km=None, hC_km=None,
                  window=(-3430.0, -2890.0))),
    ("Fe1", dict(key="Fe1", label="Fe I 6569.214 Å", element="Fe I", multiplet="1253", lambda_A=6569.214,
                 excitation_eV=4.73, g_eff=1.375, x0_mA=6360.0, C=3.61, hW_km=47, hC_km=116,
                 window=(6020.0, 6710.0))),
    ("Ca1", dict(key="Ca1", label="Ca I 6572.779 Å", element="Ca I", multiplet="1", lambda_A=6572.779,
                 excitation_eV=0.00, g_eff=1.500, x0_mA=9870.0, C=3.30, hW_km=151, hC_km=370,
                 window=(9510.0, 10240.0))),
])
DEFAULT_MAGNETIC_LINES = ["Ti1", "Fe1", "Ca1"]

# Other lines are intentionally NOT processed with the metal-line bisector
# magnetic algorithm: H-alpha can be broad / in emission; H2O is telluric.
REFERENCE_LINES = OrderedDict([
    ("Halpha", dict(label="Hα 6562.800 Å", lambda_A=6562.800, excitation_eV=10.15,
                    g_eff=1.05, x0_mA=0.0, C=4.73, hW_km=None, hC_km=1600,
                    role="diagnostic (emission); not an automatic photospheric B measurement")),
    ("H2O", dict(label="H₂O (telluric reference)", lambda_A=None, excitation_eV=None,
                 g_eff=None, x0_mA=1400.0, C=None, hW_km=None, hC_km=None,
                 role="calibration only")),
])


def select_magnetic_lines(keys):
    if not keys:
        raise ValueError("Позначте принаймні одну спектральну лінію металу для обробки.")
    unknown = set(keys) - set(LINE_CATALOG)
    if unknown:
        raise ValueError("Невідомі спектральні лінії: " + ", ".join(sorted(unknown)))
    return [dict(LINE_CATALOG[key]) for key in LINE_CATALOG if key in keys]
