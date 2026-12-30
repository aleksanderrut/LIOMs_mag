from pathlib import Path
import re
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# =============================================================================
# USTAWIENIA
# =============================================================================

FOLDER = Path(
    r"C:\Users\aleks\Desktop\praca magisterska\LIOMs_mag\scripts\fun_cor_data\test_grudzień_2026"
)

FOLDER_WYKRESY = Path(
    r"C:\Users\aleks\Desktop\praca magisterska\spotkanie_29.12.2026\testy"
)

FOLDER_WYKRESY.mkdir(parents=True, exist_ok=True)

# Parametry układu
L = 9
N_UP = 1
J = 1.0
DELTA = 0.001
PBC = True

# Wybór parametrów
G_VALUES = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 2.0, 4.0, 6.0]
OMEGA_VALUES = [0.65]

# Wybór operatorów
OPERATORY = ["Q_289"]
# OPERATORY = ["Q_1", "Q_289", "Q_50"]

# Wybór metod
POKAZ_TRACE = True
POKAZ_RANDOM = True

# Ustawienia wykresu
FIGSIZE = (10, 6)
GRUBOSC_LINII = 1.5
CZCIONKA_LEGENDY = 12

# Zapisywanie wykresu
ZAPISZ_WYKRES = True
DPI = 300

# =============================================================================
# WCZYTYWANIE DANYCH
# =============================================================================

TAG = (
    f"PBC{str(PBC).lower()}_L_x{L}_N_up{N_UP}"
    f"_J{J}_Delta{DELTA}"
)

METODY = []

if POKAZ_TRACE:
    METODY.append(("trace", "-", "Trace"))

if POKAZ_RANDOM:
    METODY.append(("losowy", "--", "Random"))

# Wczytywanie plików
dane = {}

for metoda, styl, etykieta in METODY:

    pliki = sorted(FOLDER.glob(
        f"Korelacje_{metoda}_bez_normy_ED_vs_*_t_{TAG}_*.data"
    ))

    dane[metoda] = [
        (plik, np.genfromtxt(plik, names=True, ndmin=1))
        for plik in pliki
    ]

    print(f"{etykieta}: znaleziono {len(pliki)} plików")

# =============================================================================
# WYBIERANIE PARAMETRÓW
# =============================================================================

def pobierz_parametr(plik, tablica, parametr):

    # Parametr zapisany w kolumnie
    if parametr in tablica.dtype.names:
        return tablica[parametr]

    # Stały parametr zapisany w nazwie pliku
    dopasowanie = re.search(
        rf"_{parametr}(-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)_",
        plik.name
    )

    if dopasowanie:
        return np.full(len(tablica), float(dopasowanie.group(1)))

    raise ValueError(f"Nie znaleziono parametru {parametr}: {plik.name}")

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

            for metoda, styl, etykieta in METODY:

                znaleziono = False

                for plik, tablica in dane[metoda]:

                    if operator not in tablica.dtype.names:
                        continue

                    omega_dane = pobierz_parametr(plik, tablica, "omega0")
                    g_dane = pobierz_parametr(plik, tablica, "g")

                    maska = (
                        np.isclose(omega_dane, omega)
                        & np.isclose(g_dane, g)
                    )

                    if not np.any(maska):
                        continue

                    t = tablica["t"][maska]
                    C = tablica[operator][maska]

                    kolejnosc = np.argsort(t)

                    plt.plot(
                        t[kolejnosc],
                        C[kolejnosc],
                        color=kolor,
                        linestyle=styl,
                        linewidth=GRUBOSC_LINII,
                        label=(
                            rf"{operator}, $g={g}$, "
                            rf"$\omega_0={omega}$, {etykieta}"
                        )
                    )

                    narysowane.append((omega, g, operator, metoda))

                    znaleziono = True
                    break

                if not znaleziono:
                    print(
                        f"Brak danych: {etykieta}, "
                        f"{operator}, g={g}, omega={omega}"
                    )

plt.xlabel(r"$t$")
plt.ylabel(r"$C_Q(t)/C_Q(0)$")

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

    for linia, (omega, g, operator, metoda) in zip(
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

    # Oddzielne oznaczenia metod
    if any(met == "trace" for w, g, op, met in narysowane):

        legenda.append(
            Line2D(
                [0], [0],
                color="black",
                linestyle="-",
                label="Trace"
            )
        )

    if any(met == "losowy" for w, g, op, met in narysowane):

        legenda.append(
            Line2D(
                [0], [0],
                color="black",
                linestyle="--",
                label="Random"
            )
        )

    plt.legend(
        handles=legenda,
        loc="center left",
        bbox_to_anchor=(1.01, 0.5),
        fontsize=CZCIONKA_LEGENDY,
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

    # Liczba wyświetlonych wartości g i omega_0
    ng = len({g for w, g, op, met in narysowane})
    nw = len({w for w, g, op, met in narysowane})

    # Wyświetlone operatory
    operatory_tag = "-".join(dict.fromkeys(
        op.replace("_", "") for w, g, op, met in narysowane
    ))

    # Wyświetlone metody
    metody_tag = "_".join(dict.fromkeys(
        "random" if met == "losowy" else met
        for w, g, op, met in narysowane
    ))

    # Nazwa pliku
    nazwa = (
        f"ED_L{L}_Nup{N_UP}"
        f"_{operatory_tag}_ng{ng}_nw{nw}_{metody_tag}.png"
    )

    sciezka = FOLDER_WYKRESY / nazwa

    plt.savefig(sciezka, dpi=DPI, bbox_inches="tight")
    print(f"Zapisano wykres: {sciezka}")

# =============================================================================
# WYŚWIETLANIE WYKRESU
# =============================================================================

plt.show()