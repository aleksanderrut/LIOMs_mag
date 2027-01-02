from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt


# =============================================================================
# USTAWIENIA
# =============================================================================

# Skrypt: LIOMs_mag/plots/wykresy_2027/rys_omega_lambda.py
FOLDER_SKRYPTU = Path(__file__).resolve().parent
FOLDER_PROJEKTU = FOLDER_SKRYPTU.parent.parent

# Domyslny folder wynikow kodu LIOMS&DS.jl (jesli znajduje sie w scripts/)
FOLDER_DANE = FOLDER_PROJEKTU / "scripts" / "LIOMS&DS_data" / "wyniki"

FOLDER_WYKRESY = FOLDER_SKRYPTU / "prez_seminarium_04_01_2027"

# Parametry modelu (wspolne dla wszystkich M)
M_VALUES = [2]
J = 1.0
J_PRIME = 0.0
DELTA = 0.001
DELTA_PRIME = 0.0
OMEGA_0 = 0.65
G = 0.65

# Zakresy osi; None = automatycznie
XLIM = None          # np. (-2.0, 2.0)
YLIM = None          # np. (-0.01, 0.5)

# Wyglad wykresu
FIGSIZE = (9, 6)
FONT_SIZE = 15
POINT_SIZE = 27      # pole markera w pt^2
ALPHA = 0.8
COLORS = {2: "#1f77b4", 3: "#d97918", 4: "#2ca02c",
          5: "#9467bd", 6: "#17becf"}
GRID = True
SHOW_TITLE = True
SHOW_PLOT = True

# Zapis
SAVE_PDF = True      # przezroczyste tlo
SAVE_PNG = True      # biale tlo
DPI = 300


# =============================================================================
# WCZYTYWANIE DANYCH
# =============================================================================

def get_file_tag(M):
    L = 2 * M + 2
    return (
        f"M{M}_L{L}_J{float(J)}_Jp{float(J_PRIME)}"
        f"_d{float(DELTA)}_dp{float(DELTA_PRIME)}"
        f"_w{float(OMEGA_0)}_{float(OMEGA_0)}_nw1"
        f"_g{float(G)}_{float(G)}_ng1"
    )


def find_file(M):
    filename = f"eigenvalues_{get_file_tag(M)}.data"
    path = FOLDER_DANE / filename

    if path.is_file():
        return path

    # Julia zapisuje wyniki wzgledem folderu, w ktorym znajduje sie LIOMS&DS.jl.
    # Gdy pliku nie ma w domyslnym miejscu, poszukaj go w projekcie.
    matches = sorted(
        p for p in FOLDER_PROJEKTU.rglob(filename)
        if p.parent.name == "wyniki"
        and p.parent.parent.name == "LIOMS&DS_data"
    )
    if len(matches) == 1:
        return matches[0]
    if len(matches) > 1:
        paths = "\n".join(str(p) for p in matches)
        raise RuntimeError(f"Znaleziono kilka kopii pliku dla M={M}:\n{paths}")
    raise FileNotFoundError(f"Nie znaleziono pliku dla M={M}:\n{path}")


def load_data(M):
    path = find_file(M)
    print(f"M = {M}: {path}")

    # Kolumny: eig, alpha, omega, lambda
    data = np.loadtxt(path, ndmin=2)
    if data.shape[1] != 4:
        raise ValueError(f"Oczekiwano 4 kolumn w pliku {path}")

    omega = data[:, 2]
    lambd = data[:, 3]

    if not (np.all(np.isfinite(omega)) and np.all(np.isfinite(lambd))):
        raise ValueError(f"Niepoprawne wartosci omega lub lambda w {path}")

    print(f"  Liczba punktow: {len(omega)}")
    return omega, lambd


# =============================================================================
# RYSOWANIE WYKRESU
# =============================================================================

def main():
    if not M_VALUES or len(set(M_VALUES)) != len(M_VALUES):
        raise ValueError("M_VALUES musi zawierac rozne wartosci M.")

    plt.rcParams.update({
        "font.size": FONT_SIZE,
        "axes.labelsize": FONT_SIZE + 3,
        "legend.fontsize": FONT_SIZE,
        "xtick.labelsize": FONT_SIZE,
        "ytick.labelsize": FONT_SIZE,
        "pdf.fonttype": 42,
    })

    fig, ax = plt.subplots(figsize=FIGSIZE)

    # Pogrubiona pozioma linia dla lambda = 0
    ax.axhline(y=0.0, color="black", linewidth=2.0, zorder=0)
    cmap = plt.get_cmap("tab10")
    handles = {}

    # Najpierw rysujemy wieksze M, aby mniejsze M pozostaly widoczne na wierzchu.
    for i, M in reversed(list(enumerate(sorted(M_VALUES)))):
        omega, lambd = load_data(M)
        handles[M] = ax.scatter(
            omega, lambd,
            s=POINT_SIZE,
            color=COLORS.get(M, cmap(i % 10)),
            alpha=ALPHA,
            marker="o",
            linewidths=0,
            label=rf"$M={M}$",
        )
        # Wyroznienie punktow lezacych na lambda = 0
        mask = np.isclose(lambd, 0.0, atol=1e-10, rtol=0.0)

        ax.scatter(
            omega[mask], lambd[mask],
            s=POINT_SIZE * 2.5,
            color=COLORS.get(M, cmap(i % 10)),
            edgecolors="black",
            linewidths=1.2,
            alpha=1.0,
            zorder=5,
        )

    ax.set_xlabel(r"$\omega$")
    ax.set_ylabel(r"$\lambda$")

    if XLIM is not None:
        ax.set_xlim(*XLIM)
    if YLIM is not None:
        ax.set_ylim(*YLIM)

    if GRID:
        ax.grid(True, alpha=0.25)
        ax.set_axisbelow(True)

    if SHOW_TITLE:
        m_text = ",".join(str(M) for M in M_VALUES)
        ax.set_title(
            rf"$M={m_text},\ J={J},\ J'={J_PRIME},\ "
            rf"\Delta={DELTA},\ \Delta'={DELTA_PRIME},\ "
            rf"\omega_0={OMEGA_0},\ g={G}$",
            fontsize=FONT_SIZE + 3,
            pad=12,
        )

    ax.legend(handles=[handles[M] for M in M_VALUES],
              loc="best", frameon=False)
    fig.tight_layout()

    # Nazwa pliku zawiera parametry porownywanej serii
    m_tag = "-".join(str(M) for M in M_VALUES)
    filename = (
        f"omega_lambda_M{m_tag}_J{J}_Jp{J_PRIME}"
        f"_d{DELTA}_dp{DELTA_PRIME}_w{OMEGA_0}_g{G}"
    )

    FOLDER_WYKRESY.mkdir(parents=True, exist_ok=True)

    if SAVE_PDF:
        path = FOLDER_WYKRESY / f"{filename}.pdf"
        fig.savefig(path, transparent=True, facecolor="none",
                    edgecolor="none", bbox_inches="tight")
        print(f"Zapisano: {path}")

    if SAVE_PNG:
        path = FOLDER_WYKRESY / f"{filename}.png"
        fig.savefig(path, dpi=DPI, transparent=False,
                    facecolor="white", edgecolor="white", bbox_inches="tight")
        print(f"Zapisano: {path}")

    if SHOW_PLOT:
        plt.show()
    else:
        plt.close(fig)


if __name__ == "__main__":
    main()
