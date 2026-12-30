from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# =============================================================================
# USTAWIENIA
# =============================================================================

FOLDER = Path(
    r"C:\Users\aleks\Desktop\praca magisterska\LIOMs_mag\scripts\fun_cor_momentum_data"
)

FOLDER_WYKRESY = Path(
    r"C:\Users\aleks\Desktop\praca magisterska\spotkanie_29.12.2026\testy"
)

FOLDER_WYKRESY.mkdir(parents=True, exist_ok=True)

# Parametry układu
L = 9
M = 2
N_UP = 1
J = 1.0
JP = 0.0
DELTA = 0.001
DELTA_PRIME = 0.0

# Wybór parametrów
G_VALUES = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 2.0, 4.0, 6.0]
OMEGA_VALUES = [0.65]

# Parametry stanu losowego
SEED = 123

# Wybór operatorów
OPERATORY = ["Q_289"]

# Kolumny operatorów (indeksowanie od zera)
KOLUMNY_OPERATOROW = {
    "Q_289": 3,
}

# Normalizacja C(t)/C(0)
NORMALIZUJ = True

# Ustawienia wykresu
FIGSIZE = (10, 6)
GRUBOSC_LINII = 1.5
STYL_LINII = "--"

# Zapisywanie wykresu
ZAPISZ_WYKRES = True
DPI = 300

# =============================================================================
# WCZYTYWANIE DANYCH
# =============================================================================

TAG = (
    f"L{L}_M{M}_N_up{N_UP}_J{J}_Jp{JP}"
    f"_d{DELTA}_dp{DELTA_PRIME}"
)

pliki = sorted(FOLDER.glob(
    f"Korelacje_Lanczos_gauss_{TAG}_*_seed{SEED}.data"
))

dane = [
    (plik, np.loadtxt(plik, ndmin=2))
    for plik in pliki
]

print(f"Random: znaleziono {len(pliki)} plików")

# =============================================================================
# RYSOWANIE WYKRESU
# =============================================================================

plt.figure(figsize=FIGSIZE)

kolory = plt.get_cmap("tab20")
indeks_koloru = 0
narysowane = []

for omega in OMEGA_VALUES:
    for g in G_VALUES:
        for operator in OPERATORY:

            kolor = kolory(indeks_koloru % 20)
            indeks_koloru += 1

            kolumna_operatora = KOLUMNY_OPERATOROW[operator]
            znaleziono = False

            for plik, tablica in dane:

                if kolumna_operatora >= tablica.shape[1]:
                    continue

                # Kolumny: omega_0, g, t, C_Q1, ...
                maska = (
                    np.isclose(tablica[:, 0], omega)
                    & np.isclose(tablica[:, 1], g)
                )

                if not np.any(maska):
                    continue

                t = tablica[maska, 2]
                C = tablica[maska, kolumna_operatora]

                # Sortowanie względem czasu
                kolejnosc = np.argsort(t)

                t = t[kolejnosc]
                C = C[kolejnosc]

                # Opcjonalna normalizacja
                if NORMALIZUJ:

                    indeksy_t0 = np.where(np.isclose(t, 0.0))[0]

                    if len(indeksy_t0) == 0:
                        print(f"Brak t=0: g={g}, omega={omega}")
                        continue

                    C0 = C[indeksy_t0[0]]

                    if abs(C0) < 1e-12:
                        print(f"C(0) bliskie zeru: g={g}, omega={omega}")
                        continue

                    C = C / C0

                plt.plot(
                    t,
                    C,
                    color=kolor,
                    linestyle=STYL_LINII,
                    linewidth=GRUBOSC_LINII,
                    label=(
                        rf"{operator}, $g={g}$, "
                        rf"$\omega_0={omega}$, Random"
                    )
                )

                narysowane.append((omega, g, operator))
                znaleziono = True
                break

            if not znaleziono:
                print(f"Brak danych: {operator}, g={g}, omega={omega}")

plt.xlabel(r"$t$")

if NORMALIZUJ:
    plt.ylabel(r"$C_Q(t)/C_Q(0)$")
else:
    plt.ylabel(r"$C_Q(t)$")

# =============================================================================
# TYTUŁ WYKRESU
# =============================================================================

tytul = rf"$L={L},\ N_\uparrow={N_UP},\ J={J},\ \Delta={DELTA}$"

if len(OMEGA_VALUES) == 1:
    tytul += rf", $\omega_0={OMEGA_VALUES[0]}$"

if len(OPERATORY) == 1:
    tytul += rf", ${OPERATORY[0]}$"

plt.title(tytul)

# =============================================================================
# LEGENDA POZA WYKRESEM
# =============================================================================

if plt.gca().lines:

    uchwyty = {}

    for linia, (omega, g, operator) in zip(
        plt.gca().lines, narysowane
    ):

        klucz = (omega, g, operator)

        if klucz not in uchwyty:

            etykieta = rf"$g={g:g}$"

            if len(OMEGA_VALUES) > 1:
                etykieta += rf", $\omega_0={omega:g}$"

            if len(OPERATORY) > 1:
                etykieta += f", {operator}"

            uchwyty[klucz] = Line2D(
                [0], [0],
                color=linia.get_color(),
                linewidth=2,
                label=etykieta
            )

    legenda = list(uchwyty.values())

    legenda.append(
        Line2D(
            [0], [0],
            color="black",
            linestyle=STYL_LINII,
            label="Random"
        )
    )

    plt.legend(
        handles=legenda,
        loc="center left",
        bbox_to_anchor=(1.01, 0.5),
        fontsize=12,
        handlelength=1.5,
        handletextpad=0.4,
        labelspacing=0.3,
        borderpad=0.3
    )

plt.grid(alpha=0.25)
plt.tight_layout()

# =============================================================================
# ZAPIS WYKRESU
# =============================================================================

if ZAPISZ_WYKRES and narysowane:

    ng = len({g for w, g, op in narysowane})
    nw = len({w for w, g, op in narysowane})

    operatory_tag = "-".join(dict.fromkeys(
        op.replace("_", "") for w, g, op in narysowane
    ))

    norma_tag = "norm" if NORMALIZUJ else "bez_normy"

    nazwa = (
        f"LANCZOS_L{L}_M{M}_Nup{N_UP}"
        f"_{operatory_tag}_ng{ng}_nw{nw}_random_{norma_tag}.png"
    )

    sciezka = FOLDER_WYKRESY / nazwa

    plt.savefig(sciezka, dpi=DPI, bbox_inches="tight")
    print(f"Zapisano wykres: {sciezka}")

# =============================================================================
# WYŚWIETLANIE WYKRESU
# =============================================================================

plt.show()