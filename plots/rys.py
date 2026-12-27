from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

FOLDER = Path(r"C:\Users\aleks\Desktop\praca magisterska\LIOMs_mag\scripts")

PLIK_ED = FOLDER / "fun_cor_data" / (
    "correlation_of_Q_289_vs_t_PBCtrue_L_x6_N_up1_J1.0_Delta0.001_omega00.65_g1.0"
    "_nk0_r0_tmin0.0_tmax100.0_nt501.data"
)

PLIK_LANCZOS = FOLDER / "fun_cor_momentum_data" / (
    "Korelacje_Lanczos_fermion_bozon_L6_M2_N_up1_J1.0_Jp0.0_d0.001_dp0.0"
    "_wmin0.65_wmax0.65_gmin1.0_gmax1.0_tmin0.0_tmax100.0_nk0_r0_phonontrue.data"
)

# WCZYTANIE DANYCH
ed = np.loadtxt(PLIK_ED, skiprows=1)
lanczos = np.loadtxt(PLIK_LANCZOS)

# WYKRES
plt.figure(figsize=(9, 5))

plt.plot(lanczos[:, 2], lanczos[:, 3], label="Lanczos", color="tab:blue")
plt.plot(ed[:, 0], ed[:, 1], "--", label="ED", color="tab:orange")

plt.xlabel(r"$t$")
plt.ylabel(r"$C_{Q_{289}}(t)$")
plt.legend()
plt.grid(alpha=0.25)
plt.tight_layout()
plt.show()