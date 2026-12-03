from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

# =============================================================================
# PARAMETRY UŻYTKOWNIKA

folder = Path(
    r"C:\Users\aleks\Desktop\praca magisterska\meeting_08.12.2026\check\test\fun_cor_data_test_4"
)

g = 0.0
omega0 = 0.0

L = 9
N_up = 1
J = 1.0
Delta = 0.001

# WYBÓR OPERATORÓW
operatory = [
    "Q_225",
    "H",
    # "Q_289",
]

# WYBÓR METOD
RYSUJ_K0 = True
RYSUJ_K4 = True
RYSUJ_TRACE = True
RYSUJ_LOSOWY = True

# ZAKRES CZASOWY
t_min = 0
t_max = 100

# ZAPIS WYKRESÓW
ZAPISZ = False

# =============================================================================
# NAZWY PLIKÓW

parametry = (
    f"PBCtrue_L_x{L}_N_up{N_up}_J{J}_Delta{Delta}"
    f"_omega0{float(omega0)}_g{float(g)}"
)

metody = [
    (
        RYSUJ_K0,
        f"Korelacje_fermion_bozon_bez_normy_ED_vs_punkt_t_{parametry}_nk0_r-1_*.data",
        r"$k=0$",
        "tab:blue"
    ),
    (
        RYSUJ_K4,
        f"Korelacje_fermion_bozon_bez_normy_ED_vs_punkt_t_{parametry}_nk4_r-1_*.data",
        rf"$k=8\pi/{L}$",
        "tab:orange"
    ),
    (
        RYSUJ_TRACE,
        f"Korelacje_trace_bez_normy_ED_vs_punkt_t_{parametry}_*.data",
        "Trace",
        "tab:gray"
    ),
    (
        RYSUJ_LOSOWY,
        f"Korelacje_losowy_bez_normy_ED_vs_punkt_t_{parametry}_*.data",
        "Random state",
        "tab:green"
    ),
]

# =============================================================================
# WCZYTYWANIE DANYCH

dane_metod = []

for aktywna, wzorzec, etykieta, kolor in metody:

    if not aktywna:
        continue

    pliki = sorted(folder.glob(wzorzec))

    if not pliki:
        print(f"Nie znaleziono pliku: {etykieta}")
        continue

    if len(pliki) > 1:
        print(f"Znaleziono kilka plików: {etykieta}")
        continue

    plik = pliki[0]

    with open(plik, "r") as f:
        kolumny = f.readline().split()

    dane = np.loadtxt(plik, skiprows=1, ndmin=2)

    dane_metod.append((dane, kolumny, etykieta, kolor))

    print(f"Wczytano: {plik.name}")

# =============================================================================
# RYSOWANIE

for operator in operatory:

    fig, ax = plt.subplots(figsize=(11, 6))

    narysowano = False

    for dane, kolumny, etykieta, kolor in dane_metod:

        if operator not in kolumny:
            print(f"Brak kolumny {operator}: {etykieta}")
            continue

        t = dane[:, kolumny.index("t")]
        C = dane[:, kolumny.index(operator)]

        ax.plot(
            t, C,
            color=kolor,
            linewidth=1.8,
            label=etykieta
        )

        narysowano = True

        # SPRAWDZENIE STALOSCI FUNKCJI KORELACJI
        print(
            f"{operator:8s} | {etykieta:20s} | "
            f"C(0) = {C[0]:.10f} | "
            f"max |C(t)-C(0)| = {np.max(np.abs(C-C[0])):.4e}"
        )

    if not narysowano:
        plt.close(fig)
        continue

    if operator == "H":
        nazwa_operatora = r"H"
    else:
        nazwa_operatora = rf"Q_{{{operator.split('_', 1)[1]}}}"

    ax.set_xlabel(r"$t$", fontsize=15)
    ax.set_ylabel(rf"$C_{{{nazwa_operatora}}}(t)$", fontsize=15)

    ax.set_title(
        rf"${nazwa_operatora}$: "
        rf"$L={L},\ N_F={N_up},\ J={J},\ "
        rf"\Delta={Delta},\ \omega_0={omega0},\ g={g}$",
        fontsize=13
    )

    ax.set_xlim(t_min, t_max)
    ax.ticklabel_format(axis="y", useOffset=False)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=12)

    fig.tight_layout()

    if ZAPISZ:
        fig.savefig(
            folder / f"{operator}_omega0{omega0}_g{g}.png",
            dpi=300,
            bbox_inches="tight"
        )

plt.show()