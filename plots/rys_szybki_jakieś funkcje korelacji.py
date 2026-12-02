from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

# =============================================================================
# USTAWIENIA
# =============================================================================

FOLDER_DANE = Path(
    r"C:\Users\aleks\Desktop\praca magisterska\meeting_08.12.2026\check\test\fun_cor_data_test_2"
)

FONT_SIZE = 14
plt.rcParams["font.size"] = FONT_SIZE

# WYBOR KRZYWYCH
POKAZ_NK0 = True
POKAZ_NK4 = True
POKAZ_LOSOWY = False
POKAZ_TRACE = False

# PARAMETRY WYKRESU
LINE_WIDTH = 2.2
FIGSIZE = (13, 6.5)

X_MIN = 0.0
X_MAX = 10.0

Y_MIN = None
Y_MAX = None

show_plot = True
save_png = False
save_pdf = False

# =============================================================================
# WYSZUKIWANIE PLIKOW
# =============================================================================

def znajdz_plik(pattern):
    pliki = sorted(FOLDER_DANE.glob(pattern))

    if len(pliki) == 0:
        print(f"Nie znaleziono pliku: {pattern}")
        return None

    return pliki[0]


PLIK_NK0 = znajdz_plik("Korelacje_fermion_bozon*_nk0_*.data")
PLIK_NK4 = znajdz_plik("Korelacje_fermion_bozon*_nk4_*.data")
PLIK_LOSOWY = znajdz_plik("Korelacje_losowy*.data")
PLIK_TRACE = znajdz_plik("Korelacje_trace*.data")

# =============================================================================
# WCZYTYWANIE DANYCH - TYLKO t ORAZ Q_289
# =============================================================================

def wczytaj_q289(plik):

    with plik.open("r", encoding="utf-8-sig") as f:
        kolumny = f.readline().strip().split()

    if "t" not in kolumny:
        raise ValueError(f"Brak kolumny 't' w pliku {plik.name}")

    if "Q_289" not in kolumny:
        raise ValueError(f"Brak kolumny 'Q_289' w pliku {plik.name}")

    it = kolumny.index("t")
    iq = kolumny.index("Q_289")

    dane = np.loadtxt(
        plik,
        skiprows=1,
        usecols=(it, iq),
        ndmin=2
    )

    t = dane[:, 0]
    C = dane[:, 1]

    return t, C


# =============================================================================
# RYSOWANIE POJEDYNCZEJ KRZYWEJ
# =============================================================================

def rysuj_krzywa(ax, plik, label, color, style="-"):

    t, C = wczytaj_q289(plik)

    print(f"\n{label}")
    print(f"Plik: {plik}")
    print(f"Liczba punktow: {len(t)}")
    print(f"t[:5] = {t[:5]}")
    print(f"C[:5] = {C[:5]}")
    print(f"C_min = {np.nanmin(C):.12g}")
    print(f"C_max = {np.nanmax(C):.12g}")

    ax.plot(
        t,
        C,
        linestyle=style,
        linewidth=LINE_WIDTH,
        color=color,
        label=label
    )


# =============================================================================
# MAIN
# =============================================================================

def main():

    print("FOLDER DANYCH:", FOLDER_DANE)
    print("nk0    :", PLIK_NK0)
    print("nk4    :", PLIK_NK4)
    print("losowy :", PLIK_LOSOWY)
    print("trace  :", PLIK_TRACE)

    fig, ax = plt.subplots(figsize=FIGSIZE)

    # STAN k = 0
    if POKAZ_NK0 and PLIK_NK0 is not None:

        rysuj_krzywa(
            ax,
            PLIK_NK0,
            r"$k=0$",
            "tab:blue"
        )

    # STAN k = 8pi/9
    if POKAZ_NK4 and PLIK_NK4 is not None:

        rysuj_krzywa(
            ax,
            PLIK_NK4,
            r"$k=8\pi/9$",
            "tab:orange"
        )

    # STAN LOSOWY
    if POKAZ_LOSOWY and PLIK_LOSOWY is not None:

        rysuj_krzywa(
            ax,
            PLIK_LOSOWY,
            "Random state",
            "tab:green"
        )

    # KORELACJA SLADOWA
    if POKAZ_TRACE and PLIK_TRACE is not None:

        rysuj_krzywa(
            ax,
            PLIK_TRACE,
            r"Trace, $T=\infty$",
            "#444444"
        )

    # =========================================================================
    # USTAWIENIA WYKRESU
    # =========================================================================

    ax.set_xlabel(r"$t$")
    ax.set_ylabel(r"$C_{Q_{289}}(t)$")

    ax.set_title(
        r"$Q_{289}$, Test 2: "
        r"$L=9,\ N_{\uparrow}=1,\ J=0.0,\ \Delta=0.001,\ "
        r"\omega_0=0.0,\ g=1.0,\ \mathrm{PBC}=true,\ r=-1$"
    )

    ax.grid(True, alpha=0.25)

    if X_MIN is not None or X_MAX is not None:
        ax.set_xlim(X_MIN, X_MAX)

    if Y_MIN is not None or Y_MAX is not None:
        ax.set_ylim(Y_MIN, Y_MAX)

    if ax.lines:
        ax.legend(frameon=False)
    else:
        print("UWAGA: Brak krzywych do narysowania.")

    print(f"\nLiczba narysowanych krzywych: {len(ax.lines)}")

    plt.tight_layout()

    # =========================================================================
    # ZAPIS WYKRESU
    # =========================================================================

    if save_png:

        fig.savefig(
            FOLDER_DANE / "Q289_test2.png",
            dpi=300,
            bbox_inches="tight"
        )

    if save_pdf:

        fig.savefig(
            FOLDER_DANE / "Q289_test2.pdf",
            bbox_inches="tight"
        )

    if show_plot:
        plt.show()

    plt.close(fig)


if __name__ == "__main__":
    main()