from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

FOLDER = Path(r"C:\Users\aleks\Desktop\praca magisterska\LIOMs_mag\scripts\fun_cor_momentum_data")

# TAG = ("L6_M2_N_upall_J1.0_Jp0.0_d0.001_dp0.0"
#        "_wmin0.65_wmax0.65_gmin0.0_gmax5.0_tmin0.0_tmax100.0")

TAG = ("L6_M2_N_upall_J1.0_Jp0.0_d0.001_dp0.0"
       "_wmin0.65_wmax0.65_gmin0.0_gmax1.5_tmin0.0_tmax100.0")

PLIK_KONKRETNY = FOLDER / f"Korelacje_Lanczos_fermion_bozon_{TAG}_nk0_r0_phonontrue.data"
PLIK_GAUSS = FOLDER / f"Korelacje_Lanczos_gauss_{TAG}_seed123.data"

konkretny = np.loadtxt(PLIK_KONKRETNY)
gauss = np.loadtxt(PLIK_GAUSS)

operatory = [
    # (1, r"$Q_1$"),
    # (2, r"$Q_2$"),
    # (3, r"$Q_3$"),
    # (4, r"$Q_4$"),
    # (5, r"$Q_5$"),
    (6, r"$Q_6$"),
]

# Wybór wyświetlanych wartości g
g_values = [0.0,0.5,1.0]

kolory = plt.cm.tab10(np.linspace(0, 1, len(g_values)))

plt.figure(figsize=(12, 7))

for a, nazwa in operatory:

    for i, g in enumerate(g_values):

        maska_konkretny = np.isclose(konkretny[:, 1], g)
        maska_gauss = np.isclose(gauss[:, 1], g)

        plt.plot(konkretny[maska_konkretny, 2],
                 konkretny[maska_konkretny, a+2],
                 color=kolory[i], linestyle="-",
                 label=f"{nazwa}, g={g:.2f} – fermion–fonon")

        plt.plot(gauss[maska_gauss, 2],
                 gauss[maska_gauss, a+2],
                 color=kolory[i], linestyle="--",
                 label=f"{nazwa}, g={g:.2f} – Gauss")

plt.xlabel(r"$t$")
plt.ylabel(r"$C_Q(t)$")
plt.xlim(0, 100)
plt.legend(ncol=2, fontsize=9)
plt.grid(alpha=0.25)
plt.tight_layout()
plt.show()