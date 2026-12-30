from pathlib import Path
import re
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# =============================================================================
# USTAWIENIA
# =============================================================================

FOLDER_ED = Path(
    r"C:\Users\aleks\Desktop\praca magisterska\LIOMs_mag\scripts\fun_cor_data\test_grudzień_2026"
)

FOLDER_LANCZOS = Path(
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
PBC = True
SEED = 123

# Wybór parametrów
G_VALUES = [0.2, 0.4, 0.6, 0.8, 1.0]
OMEGA_VALUES = [0.65]

# Wybór operatora
OPERATOR = "Q_289"
KOLUMNA_LANCZOS = 3

# Wybór metod
POKAZ_ED_TRACE = True
POKAZ_ED_RANDOM = True
POKAZ_LANCZOS_RANDOM = True

# Ustawienia wykresu
FIGSIZE = (10, 6)
GRUBOSC_LINII = 1.5
CZCIONKA_LEGENDY = 12

# Zapis wykresu
ZAPISZ_WYKRES = True
DPI = 300

# =============================================================================
# WCZYTYWANIE DANYCH ED
# =============================================================================

TAG_ED = (
    f"PBC{str(PBC).lower()}_L_x{L}_N_up{N_UP}"
    f"_J{J}_Delta{DELTA}"
)

DANE_ED = {}

for metoda in ["trace", "losowy"]:

    pliki = sorted(
        FOLDER_ED.glob(
            f"Korelacje_{metoda}_bez_normy_ED_vs_*_t_{TAG_ED}_*.data"
        ),
        key=lambda p: p.stat().st_mtime,
        reverse=True
    )

    DANE_ED[metoda] = [
        (plik, np.genfromtxt(plik, names=True, ndmin=1))
        for plik in pliki
    ]

# =============================================================================
# WCZYTYWANIE DANYCH LANCZOSA
# =============================================================================

TAG_LANCZOS = (
    f"L{L}_M{M}_N_up{N_UP}_J{J}_Jp{JP}"
    f"_d{DELTA}_dp{DELTA_PRIME}"
)

pliki_lanczos = sorted(
    FOLDER_LANCZOS.glob(
        f"Korelacje_Lanczos_gauss_{TAG_LANCZOS}_*_seed{SEED}.data"
    ),
    key=lambda p: p.stat().st_mtime,
    reverse=True
)

DANE_LANCZOS = [
    (plik, np.loadtxt(plik, ndmin=2))
    for plik in pliki_lanczos
]

# =============================================================================
# WYBIERANIE PARAMETRÓW ED
# =============================================================================

def pobierz_parametr(plik, tablica, parametr):

    if parametr in tablica.dtype.names:
        return tablica[parametr]

    dopasowanie = re.search(
        rf"_{parametr}(-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)_",
        plik.name
    )

    if dopasowanie:
        return np.full(len(tablica), float(dopasowanie.group(1)))

    raise ValueError(f"Nie znaleziono parametru {parametr}")


def pobierz_ED(metoda, omega, g):

    for plik, dane in DANE_ED[metoda]:

        if OPERATOR not in dane.dtype.names:
            continue

        omega_dane = pobierz_parametr(plik, dane, "omega0")
        g_dane = pobierz_parametr(plik, dane, "g")

        maska = (
            np.isclose(omega_dane, omega)
            & np.isclose(g_dane, g)
        )

        if np.any(maska):

            t = dane["t"][maska]
            C = dane[OPERATOR][maska]

            kolejnosc = np.argsort(t)

            print(f"ED {metoda}: {plik.name}")

            return t[kolejnosc], C[kolejnosc]

    return None

# =============================================================================
# WYBIERANIE PARAMETRÓW LANCZOSA
# =============================================================================

def pobierz_Lanczos(omega, g):

    for plik, dane in DANE_LANCZOS:

        if KOLUMNA_LANCZOS >= dane.shape[1]:
            continue

        maska = (
            np.isclose(dane[:, 0], omega)
            & np.isclose(dane[:, 1], g)
        )

        if np.any(maska):

            t = dane[maska, 2]
            C = dane[maska, KOLUMNA_LANCZOS]

            kolejnosc = np.argsort(t)

            t = t[kolejnosc]
            C = C[kolejnosc]

            # Normalizacja Lanczosa
            indeksy_t0 = np.where(np.isclose(t, 0.0))[0]

            if len(indeksy_t0) == 0:
                print("Lanczos: brak t=0")
                continue

            C0 = C[indeksy_t0[0]]

            if abs(C0) < 1e-12:
                print("Lanczos: C(0) bliskie zeru")
                continue

            C = C / C0

            print(f"Lanczos Random: {plik.name}")

            return t, C

    return None

# =============================================================================
# RYSOWANIE WYKRESU
# =============================================================================

plt.figure(figsize=FIGSIZE)

kolory = plt.get_cmap("tab20")
indeks_koloru = 0
narysowane = []

METODY = []

if POKAZ_ED_TRACE:
    METODY.append(("ED Trace", "-"))

if POKAZ_ED_RANDOM:
    METODY.append(("ED Random", "--"))

if POKAZ_LANCZOS_RANDOM:
    METODY.append(("Lanczos Random", "-."))

for omega in OMEGA_VALUES:
    for g in G_VALUES:

        kolor = kolory(indeks_koloru % 20)
        indeks_koloru += 1

        for metoda, styl in METODY:

            if metoda == "ED Trace":
                wynik = pobierz_ED("trace", omega, g)

            elif metoda == "ED Random":
                wynik = pobierz_ED("losowy", omega, g)

            else:
                wynik = pobierz_Lanczos(omega, g)

            if wynik is None:
                print(f"Brak danych: {metoda}, g={g}, omega={omega}")
                continue

            t, C = wynik

            plt.plot(
                t,
                C,
                color=kolor,
                linestyle=styl,
                linewidth=GRUBOSC_LINII,
                label=rf"$g={g}$, {metoda}"
            )

            narysowane.append((omega, g, metoda))

plt.xlabel(r"$t$")
plt.ylabel(r"$C_Q(t)/C_Q(0)$")

# =============================================================================
# TYTUŁ WYKRESU
# =============================================================================

tytul = (
    rf"$L={L},\ N_\uparrow={N_UP},\ J={J},"
    rf"\ \Delta={DELTA},\ {OPERATOR}$"
)

if len(G_VALUES) == 1:
    tytul += rf", $g={G_VALUES[0]}$"

if len(OMEGA_VALUES) == 1:
    tytul += rf", $\omega_0={OMEGA_VALUES[0]}$"

plt.title(tytul)

# =============================================================================
# LEGENDA POZA WYKRESEM
# =============================================================================

legenda = []

# Oznaczenia kolorów, jeśli wybrano kilka parametrów
if len(G_VALUES) * len(OMEGA_VALUES) > 1:

    uchwyty = {}

    for linia, (omega, g, metoda) in zip(
        plt.gca().lines, narysowane
    ):

        if (omega, g) not in uchwyty:

            etykieta = rf"$g={g:g}$"

            if len(OMEGA_VALUES) > 1:
                etykieta += rf", $\omega_0={omega:g}$"

            uchwyty[(omega, g)] = Line2D(
                [0], [0],
                color=linia.get_color(),
                linewidth=2,
                label=etykieta
            )

    legenda.extend(uchwyty.values())

# Oznaczenia stylów linii
for metoda, styl in METODY:

    if any(met == metoda for w, g, met in narysowane):

        legenda.append(
            Line2D(
                [0], [0],
                color="black",
                linestyle=styl,
                linewidth=GRUBOSC_LINII,
                label=metoda
            )
        )

if legenda:

    plt.legend(
        handles=legenda,
        loc="center left",
        bbox_to_anchor=(1.01, 0.5),
        fontsize=CZCIONKA_LEGENDY,
        handlelength=2.5,
        handletextpad=0.4,
        labelspacing=0.4,
        borderpad=0.4
    )

plt.grid(alpha=0.25)
plt.tight_layout()

# =============================================================================
# ZAPIS WYKRESU
# =============================================================================

if ZAPISZ_WYKRES and narysowane:

    ng = len({g for w, g, met in narysowane})
    nw = len({w for w, g, met in narysowane})

    metody_tag = "-".join(dict.fromkeys(
        met.replace(" ", "_") for w, g, met in narysowane
    ))

    nazwa = (
        f"POROWNANIE_ED_LANCZOS_L{L}_Nup{N_UP}"
        f"_{OPERATOR.replace('_', '')}"
        f"_ng{ng}_nw{nw}_{metody_tag}.png"
    )

    sciezka = FOLDER_WYKRESY / nazwa

    plt.savefig(sciezka, dpi=DPI, bbox_inches="tight")
    print(f"Zapisano wykres: {sciezka}")

# =============================================================================
# WYŚWIETLANIE WYKRESU
# =============================================================================

plt.show()