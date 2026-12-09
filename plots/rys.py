import numpy as np
import matplotlib.pyplot as plt

# =============================================================================
# PARAMETRY
# =============================================================================

filename = r"C:\Users\aleks\Desktop\praca magisterska\LIOMs_mag\scripts\fun_cor_data\Korelacje_fermion_bozon_bez_normy_ED_vs_punkt_t_PBCtrue_L_x6_N_up1_J1.0_Delta0.001_omega00.65_g1.0_nk0_r-1_tmin0.0_tmax100.0_nt201.data"

OPERATORY = ["Q_289"]

Y_MIN = -1.0
Y_MAX = 2.5

X_MIN = 0
X_MAX = 100

# =============================================================================
# WCZYTANIE DANYCH
# =============================================================================

with open(filename) as f:
    headers = f.readline().split()

data = np.loadtxt(filename, skiprows=1)

t = data[:, headers.index("t")]

# =============================================================================
# WYKRES
# =============================================================================

plt.figure(figsize=(12, 6))

for operator in OPERATORY:
    plt.plot(t, data[:, headers.index(operator)], label=operator)

plt.xlabel(r"$t$", fontsize=14)
plt.ylabel(r"$C_Q(t)$", fontsize=14)

plt.xlim(X_MIN, X_MAX)
plt.ylim(Y_MIN, Y_MAX)

plt.legend()
plt.grid(alpha=0.3)
plt.tight_layout()
plt.show()