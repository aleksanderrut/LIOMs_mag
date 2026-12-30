from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

# =============================================================================
# USTAWIENIA
# =============================================================================

PLIK = Path(r"C:\Users\aleks\Desktop\praca magisterska\LIOMs_mag\scripts\fun_cor_momentum_data\Korelacje_Lanczos_gauss_L9_M2_N_up1_J1.0_Jp0.0_d0.001_dp0.0_wmin0.65_wmax0.65_gmin0.65_gmax0.65_tmin0.0_tmax100.0_R10_seed123.data")

KOLUMNA_X = 3
KOLUMNY_Y = [4]

POMIN_WIERSZE = 0  # 1, jeśli plik ma nagłówek

XLABEL = r"$t$"
YLABEL = r"$C(t)$"

# =============================================================================
# WCZYTANIE DANYCH
# =============================================================================

dane = np.loadtxt(PLIK, skiprows=POMIN_WIERSZE, ndmin=2)

# =============================================================================
# WYKRES
# =============================================================================

plt.figure(figsize=(10, 6))

for kolumna in KOLUMNY_Y:
    plt.plot(
        dane[:, KOLUMNA_X - 1],
        dane[:, kolumna - 1],
        label=f"Kolumna {kolumna}"
    )

plt.xlabel(XLABEL)
plt.ylabel(YLABEL)
plt.legend()
plt.grid(alpha=0.25)
plt.tight_layout()
plt.show()