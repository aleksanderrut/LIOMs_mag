using ArgParse
using SparseArrays
using LinearAlgebra
using DelimitedFiles
using Random

# Ścieżkę to pliku z bazą 
const FOLDER_BAZY = joinpath(@__DIR__, "LIOMS&DS_data", "bazy")

# Badane opertory
const OPERATORY = [
    ("Q_1", [ #Q_289
        (105, 1.0),
        (193, 1.0),     
    ]),
#     ("Q_2", [ #Q_50
#         (31, 4.0),   # 20|20
#     ]),
#     ("Q_3", [ #Q_300
#         (206, 1.0),  # 13|13
#         (200, 1.0),  # 13|31
#         (118, 1.0),  # 31|13
#         (112, 1.0),  # 31|31
#     ]),
#     ("Q_4", [ #z DS
#         (46, 1.0),    
#     ]),
#     ("Q_5", [ #z DS
#         (1, 1.0),    
#     ]),
#     ("Q_6", [ # DS eig4
#         (1,  0.51064132867284628),
#         (7, -0.50336357930278619),
#         (5, -0.19219826786353256),
# ]),
]

# Uogólniony opertor z puli: (1,S+,Sz,S-)
function dzialaj_na_stan(state, operatory, przesuniecie, L)
    #Opis:
    #state - stan na który działamy
    #operatory - operatory z puli: (1,S+,Sz,S-)
    #[rzesuniecie - presunięcie na łancuchu - tranlacje tego operotrra po całym ukłądzie
    new_state = state
    amplituda = 1.0
    for (x, op) in enumerate(operatory)
        bit_s = mod(przesuniecie + x - 1, L) # Numer bitu, z uwzględnieniem translacji
        spin = (new_state >> bit_s) & 1
        if op == 0
            # I |0> = |0>
            # I |1> = |1>
            continue
        elseif op == 1
            # S+ |0> = |1>
            # S+ |1> = 0
            if spin == 1
                return nothing
            end
            new_state = new_state ⊻ (1 << bit_s)
        elseif op == 2
            # Sz |0> = -1/2 |0>
            # Sz |1> = +1/2 |1>
            amplituda *= spin - 0.5
        elseif op == 3
            # S- |1> = |0>
            # S- |0> = 0
            if spin == 0
                return nothing
            end
            new_state = new_state ⊻ (1 << bit_s)
        end
    end
    return new_state, amplituda
end

# Metdoa Lanczosa - moja implemetacja
function lanczos(A, q0, q1, beta1; m::Int=10, zapisuj_energie::Bool=true)
    # Macierz T ma rozmiar co najwyżej m, a Q ma n wierszy i m kolumn.
    n = size(A, 1)
    max_iter = min(n, m)
    max_iter >= 1 || error("Pusta przestrzeń Kryłowa")
    # Normalizujemy wektor początkowy q₁
    q = ComplexF64.(q1)
    q = q / norm(q)
    # println("norma_na_początku_lanczosa = ", norm(q))
    # Początkowy poprzedni wektor q₀
    q_previous = ComplexF64.(q0)
    # Początkowa wartość β₁
    beta = zeros(Float64, max_iter)
    beta[1] = Float64(beta1)
    # Macierz wektorów Lanczosa ; Q = [q₁ q₂ ... qₙ]
    Q = zeros(ComplexF64, n, max_iter)
    Q[:, 1] = q
    # Współczynniki macierzy trójdiagonalnej - T
    alpha = zeros(Float64, max_iter)
    energie = zeros(Float64, max_iter, 2)

    for j in 1:max_iter
        # println("\n==============================")
        # println("ITERACJA: ", j)
        # println("==============================")
        # println("q_$(j - 1) = ")
        # display(q_previous)
        # println("q_$j = ")
        # display(q)
        # println("beta_$j = ", beta[j])
        # αⱼ = qⱼᵀ A qⱼ
        Aq = A * q
        alpha[j] = real(dot(q, Aq))
        # println("alpha_$j = ", alpha[j])
        if zapisuj_energie
            T_j = SymTridiagonal(alpha[1:j], beta[2:j])
            energie[j, 1] = j
            energie[j, 2] = eigmin(T_j)
        end
        # wⱼ₊₁ = A qⱼ - βⱼ qⱼ₋₁ - αⱼ qⱼ
        w = Aq - beta[j] * q_previous - alpha[j] * q
        # println("w_$(j + 1) = ")
        # display(w)
        if j < max_iter 
            # βⱼ₊₁ = ||wⱼ₊₁||
            beta[j + 1] = norm(w)
            # println("beta_$(j + 1) = ", beta[j + 1])
            if beta[j + 1] < 1e-14 # jesil beta robi się zamałe algorytm się zatrzymuje 
                T = SymTridiagonal(alpha[1:j], beta[2:j])
                return T, Q[:, 1:j], energie[1:j, :]
            end
            # qⱼ₊₁ = wⱼ₊₁ / βⱼ₊₁
            q_next = w / beta[j + 1]
            # println("q_$(j + 1) = ")
            # display(q_next)
            # Zapisujemy qⱼ₊₁ w macierzy Q
            Q[:, j + 1] = q_next
            # Przygotowujemy następną iterację
            q_previous = q
            q = q_next
        end
    end
    # Budujemy macierz trójdiagonalną
    T = SymTridiagonal(alpha[1:max_iter], beta[2:max_iter])
    return T, Q[:, 1:max_iter], energie
end

# Dynamika Lanczosa jeden kork: t -> t + dt
function dynamika_lanczos(H, psi0, delta_t; m::Int=5)
    n = size(H, 1)
    psi0 = ComplexF64.(psi0)
    q0 = zeros(ComplexF64, n)
    beta_1 = 0.0
    norma_psi0 = norm(psi0) # Zapamiętujemy normę stanu wejściowego
    
    # Warunek zabespoczający dla czasu zero i zerowego stanu początkowego
    if norma_psi0 == 0.0 || delta_t == 0.0
        return copy(psi0)
    end

    T, Q, energie = lanczos(H, q0, psi0, beta_1; m=m, zapisuj_energie=false) # Budujemy przestrzeń Kryłowa dla aktualnego stanu
    # Diagonalizacja macierzy T = V D V†
    wynik_T = eigen(Symmetric(Matrix(T)))
    V = wynik_T.vectors
    # Stan początkowy w bazie Kryłowa
    e1 = zeros(ComplexF64, size(T, 1))
    e1[1] = 1.0
    # Jednorazowa ewolucja: t -> t + delta_t. Lanczos pracuje na znormalizowanym q1, dlatego na końcu przywracamy normę stanu wejściowego
    psi_koncowe = norma_psi0 * (Q * (V * (exp.(-im .* wynik_T.values .* delta_t) .* (adjoint(V) * e1))))

    return psi_koncowe
end

# Momentum state - sposób konstułowania bazy
const StanDrabiny = Tuple{Int,Int} # przechowuje dwa int opisuje stan drabiny
const OrbitaDrabiny = Tuple{StanDrabiny,Int} # przechowuje stan drabiny i jej okres translacji

# Translacja stanu o jedno w lewo mijesce w ramach jedej nogi
function translacja_stanu(stan::Int, L::Int)
    return ((stan << 1) & ((1 << L) - 1)) | (stan >> (L - 1))
end

# Translacja stanu o jedno w lewo w ramach całego stanu układu
function translacja_stanu(stan::StanDrabiny, L::Int)
    return (translacja_stanu(stan[1], L), translacja_stanu(stan[2], L))
end

# Znajdowanie reprezentanta i liczby translacji l
function znajdz_reprezentanta_oraz_l(stan::StanDrabiny, L::Int)
    reprezentant = stan
    l = 0
    #pierwsz translacja
    aktualny_stan = translacja_stanu(stan, L)
    aktualne_l = 1
    #każda ewentualna kolejna translacja
    while aktualny_stan != stan
        if isless(aktualny_stan, reprezentant)
            reprezentant = aktualny_stan
            l = aktualne_l
        end
        aktualny_stan = translacja_stanu(aktualny_stan, L)
        aktualne_l += 1
    end
    return reprezentant, l
end

# Generowanie reprezentantów orbit translacyjnych drabiny
function gen_orbity_drabiny(L::Int, N_up)
    orbity = OrbitaDrabiny[]
    max_stan = (1 << L) - 1 # liczba stanów + 1 
    #Pętla po fermionach
    for fermion in 0:max_stan
        if N_up != :all && count_ones(fermion) != N_up
            continue
        end
        #Pętla po bozonach
        for bozon in 0:max_stan
            stan = (fermion, bozon)
            #pierwszatranslacja stanu 
            aktualny_stan = translacja_stanu(stan, L)
            R_a = 1
            reprezentant = true

            while aktualny_stan != stan
            #wybór namnijeszego (namnijesz liczba) na reprezentatna nowego
            if aktualny_stan[1] < stan[1] || (aktualny_stan[1] == stan[1] && aktualny_stan[2] < stan[2])
                reprezentant = false
                break
            end
                aktualny_stan = translacja_stanu(aktualny_stan, L)
                R_a += 1
            end

            if reprezentant == true
                push!(orbity, (stan, R_a))
            end
        end
    end
    return orbity
end

# Generowanie bazy momentum states dla wybranego k
function gen_trans_baza_sandvik(L::Int, N_up, k::Int; orbity=gen_orbity_drabiny(L, N_up))
    baza = OrbitaDrabiny[]
    for element in orbity
        reprezentant = element[1]
        R_a = element[2]
        # Sprawdzenie warunku dopuszczalności momentum
        if mod(k * R_a, L) == 0
            push!(baza, (reprezentant, R_a))
        end
    end
    return baza
end

# Tworzy słownik odwrotny
function gen_indeks_odwrotny(baza::Vector{OrbitaDrabiny})
    indeks_odwrotny = Dict{StanDrabiny,Int}()
    for (i, element) in enumerate(baza)
        reprezentant = element[1]
        indeks_odwrotny[reprezentant] = i
    end
    return indeks_odwrotny
end

# Dodawanie elementu macierzowego w bazie momentum
function dodaj_element_ms(O, nowy_stan, amp, i, R_a, L, k, baza, indeks_odwrotny)
    # Czy mplituda nie zerowa
    if amp == 0
        return
    end
    # Znajdowanie reprezentanta nowego stanu
    reprezentant_b, l = znajdz_reprezentanta_oraz_l(nowy_stan, L)
    # Szukanie indeksu reprezentanta w bazie
    nowy_indeks = get(indeks_odwrotny, reprezentant_b, 0)
    # nie wystpeuje w bazie ten element
    if nowy_indeks == 0
        return
    end
    # Okres translacji końcowego reprezentanta
    R_b = baza[nowy_indeks][2]
    # Pęd fizyczny i czynnik fazowy
    k_fiz = 2π * k / L
    faza = exp(-im * k_fiz * l)
    # Dodanie elementu macierzowego
    O[nowy_indeks, i] += amp * faza * sqrt(R_a / R_b)
end

# Generowanie hamiltoaniu
function gen_ham_XXZ_z_fononami(L::Int, J::Real, Delta::Real, 
                       J_prime::Real, Delta_prime::Real, k::Int,
                       omega0::Real, g::Real, baza::Vector{OrbitaDrabiny},
                       indeks_odwrotny=gen_indeks_odwrotny(baza))

    ile_stanow = length(baza)
    H = spzeros(ComplexF64, ile_stanow, ile_stanow)
    # Liczba wiązań przy PBC
    liczba_polaczen = L
    if L == 2
        liczba_polaczen = 1
    end
    #pętla po stanach z symetrią translacyjną
    for i in 1:ile_stanow
        (state, state_bos), R_a = baza[i]

        h_diag = 0.0 # wkład digonalny
        # NOGA FERMIONOWA XXZ
        #pętla po połaczeniach
        for bit_s in 0:liczba_polaczen-1
            bit_t = mod(bit_s + 1, L)
            spin_s = (state >> bit_s) & 1
            spin_t = (state >> bit_t) & 1
            # Część diagonalna fermionowa Delta 
            if spin_s == spin_t
                h_diag += J * Delta / 4
            else
                h_diag -= J * Delta / 4
            end
            # Przeskok fermionowy J
            if spin_s != spin_t
                new_state = state ⊻ ((1 << bit_s) | (1 << bit_t))
                dodaj_element_ms(H, (new_state, state_bos), J/2, i, R_a, L, k, baza, indeks_odwrotny)
            end
        end

        # NOGA BOZONOWA XXZ
        #pętla po połaczeniach
        for bit_s in 0:liczba_polaczen-1
            bit_t = mod(bit_s + 1, L)
            spin_s = (state_bos >> bit_s) & 1
            spin_t = (state_bos >> bit_t) & 1
            # Część diagonalna bozonowa Delta_p
            if spin_s == spin_t
                h_diag += J * Delta_prime / 4
            else
                h_diag -= J * Delta_prime / 4
            end
            # Przeskok bozonowy J_p
            if spin_s != spin_t
                new_state_bos = state_bos ⊻ ((1 << bit_s) | (1 << bit_t))
                dodaj_element_ms(H, (state, new_state_bos), J_prime/2, i, R_a, L, k, baza, indeks_odwrotny)
            end
        end
        # ENERGIA BOZONOWA - omega_0
        h_diag += omega0 * (count_ones(state_bos) - L / 2)
        H[i, i] += h_diag #ostatni elment do cześći diagonalnej

        # SPRZĘŻENIE FERMION-BOZON
        for bit_s in 0:L-1
            spin_s = (state >> bit_s) & 1
            sz_ferm_s = spin_s - 0.5
            new_state_bos = state_bos ⊻ (1 << bit_s)
            dodaj_element_ms(H, (state, new_state_bos), g*(sz_ferm_s + 0.5),i , R_a, L, k, baza, indeks_odwrotny)
        end
    end
    dropzeros!(H) #usuwa jawnie przekazywane zera
    return H
end

# Stan początkowy jednego fermionu w bazie momentum z fononami lub bez
function gen_stan_fermion_bozon_k_ms(L, baza, indeks_odwrotny; one_phonon=true, odleglosc=0)
    state_ferm = 1
    if one_phonon == true
        state_bos = 1 << mod(odleglosc, L)
    else
        state_bos = 0
    end
    stan = (state_ferm, state_bos)
    indeks = indeks_odwrotny[stan]
    Psi_0 = zeros(ComplexF64, length(baza))
    Psi_0[indeks] = 1.0
    return Psi_0
end

# Stan początkowy z losowymi wspołczynnikami z rozkłądu Gaussa
function gen_losowy_stan_gaussowski(D::Int)
    psi_0 = randn(ComplexF64, D)
    psi_0 /= norm(psi_0)
    return psi_0
end

# Wczytaj bazę opertorów z pliku
function wczytaj_baze_operatorow(filename)
    lista = String[]
    for (numer, linia) in enumerate(eachline(filename))
        opis = String(strip(linia))
        push!(lista, opis)
    end
    println("Wczytano ", length(lista), " operatorów bazowych")
    return lista
end

# Rozpiasnie opertorów zodpowedniemi wspołczynnikami
function przygotuj_operatory(operatory, L, lista_bazy)
    nazwy = String[]
    grupy = Vector[]
    #pętla po operatorach zadeklarowanych
    for (nazwa, skladniki) in operatory
        push!(nazwy, nazwa)
        grupa = []
        #pętla po elementach tego opertora
        for (numer, wsp) in skladniki
            # Odczyt stringu z bazy operatorów
            opis = lista_bazy[numer]
            nogi = split(opis, '|')
            # Zamiana stringów na wektory liczb
            gora = [parse(Int, string(c)) for c in nogi[1]]
            dol = [parse(Int, string(c)) for c in nogi[2]]

            wspolczynnik = ComplexF64(wsp) # zamiana na liczbę zespoloną
            # Dodanie składnika do operatora
            skladnik = (gora, dol, wspolczynnik)
            push!(grupa, skladnik)
        end
        push!(grupy, grupa)
    end
    #zwracamy coś takiego 13|20 -> ([1, 3], [2, 0], 0.3 + 0.0im)
    return nazwy, grupy
end

# Tworzy pojedyńczy opertor bazoawy już jako macierz
function generuj_operator_ms(skladniki, L, k, baza, indeks_odwrotny)
    ile_stanow = length(baza)
    Q = spzeros(ComplexF64, ile_stanow, ile_stanow)
    # Pętla po stanach początkowych
    for i in 1:ile_stanow
        (state, state_bos), R_a = baza[i]
        # Sumowanie po wszystkich sąsiadach
        for przesuniecie in 0:L-1
            # Sumowanie po składnikach operatora
            for (gora, dol, wsp) in skladniki

                # Działanie na nodze fermionowej
                wynik_f = dzialaj_na_stan(state, gora, przesuniecie, L)
                if wynik_f === nothing
                    continue
                end
                # Działanie na nodze bozonowej
                wynik_b = dzialaj_na_stan(state_bos, dol, przesuniecie, L)
                if wynik_b === nothing
                    continue
                end
                new_state, amp_f = wynik_f
                new_state_bos, amp_b = wynik_b
                # Stan końcowy i całkowita amplituda
                nowy_stan = (new_state, new_state_bos)
                amplituda = wsp * amp_f * amp_b

                # Dodanie elementu macierzowego w bazie momentum
                dodaj_element_ms(Q, nowy_stan, amplituda, i, R_a, L, k, baza, indeks_odwrotny)
            end
        end
    end
    dropzeros!(Q) #usuwa jawnie przekazywane zera
    return Q
end

# Tworzy wszystkie opertory w pętli
function generuj_operatory_ms(grupy, L, k, baza, indeks_odwrotny)
    operatory = []
    for skladniki in grupy
        Q = generuj_operator_ms(skladniki, L, k, baza, indeks_odwrotny)
        push!(operatory, Q)
    end
    return operatory
end

# Liczenie funkcji korealcji z metoda Lanczosa dla konkretnego k 
function licz_korelacje_lanczos(H, operatory, Psi_0, t_values;
                              m=5, progress=false)
    # Przygotowanie stanów początkowych, tych wymnożonych przez Q
    Psi = copy(Psi_0)
    Phi = [Q * Psi_0 for Q in operatory]
    # Macierz wyników funkcji korelacji
    C = zeros(ComplexF64, length(t_values), length(operatory))

    # Pętla po czasie
    t_poprzedni = 0.0
    for (j, t) in enumerate(t_values)
        delta_t = t - t_poprzedni
        # Ewolucja stanów metodą Lanczosa
        Psi = dynamika_lanczos(H, Psi, delta_t; m=m)
        for a in eachindex(Phi)
            Phi[a] = dynamika_lanczos(H, Phi[a], delta_t; m=m)
        end
        # Obliczanie funkcji korelacji
        for (a, Q) in enumerate(operatory)
            C[j, a] = dot(Psi, Q * Phi[a])
        end
        t_poprzedni = t
        # Informacja o postępie obliczeń
        if progress == true && (j == length(t_values) || j % max(1, cld(length(t_values), 10)) == 0)
            println("Czas: ", j, "/", length(t_values), " (t = ", t, ")")
        end
    end
    return C
end

# Obliczanie komutatora dla wybranego k
function skladniki_komutatora_ms(H, Q)
    C = H * Q - Q * H
    licznik = sum(abs2, nonzeros(C))
    mianownik = sum(abs2, nonzeros(Q))
    return licznik, mianownik
end

# Uniwerslany zapis danych
function save_data(data, folder, filename; naglowki=nothing, kwargs...)
    mkpath(folder)
    # Tworzenie nazwy pliku na podstawie parametrów
    for (key, value) in kwargs
        filename *= "_$(key)$(value)"
    end
    filepath = joinpath(folder, filename * ".data")
    # Zapis danych
    open(filepath, "w") do io
        # Opcjonalny zapis nagłówków
        if naglowki !== nothing
            println(io, join(naglowki, "\t"))
        end
        writedlm(io, data, '\t')
    end
    println("Zapisano do pliku: ", filepath)
    return filepath
end

# ======== PARSER ARGUMENTÓW ========

# Przyjmowanie argumentów z terminala
function parse_args()
    s = ArgParseSettings(description="Compute XXZ ladder correlations using Lanczos")
    @add_arg_table! s begin
    # Parametry Hamiltonianu i modelu
        "--J", "-J"
            help = "Coupling strength along the first leg"
            arg_type = Float64
            default = 1.0
        "--J-prime"
            help = "Coupling strength along the second leg"
            arg_type = Float64
            default = 0.0
        "--delta", "-d"
            help = "Anisotropy parameter on the first leg"
            arg_type = Float64
            default = 0.3
        "--delta-prime"
            help = "Anisotropy parameter on the second leg"
            arg_type = Float64
            default = 0.0
        "--omega", "-w"
            help = "Omega_0 parameter"
            arg_type = Float64
            default = 1.0
        "--coupling", "-g"
            help = "Spin-phonon coupling strength"
            arg_type = Float64
            default = 1.0
        "--max-supp", "-M"
            help = "Support of operators in the saved operator basis"
            arg_type = Int
            default = 2
    # Parametry siatki omega_0
        "--grid-omega"
            help = "Number of omega_0 grid points"
            arg_type = Int
            default = 1
        "--omega-min"
            help = "Minimal omega_0"
            arg_type = Float64
            default = 0.0
        "--omega-max"
            help = "Maximal omega_0"
            arg_type = Float64
            default = 5.0
    # Parametry siatki g
        "--grid-g"
            help = "Number of g grid points"
            arg_type = Int
            default = 1
        "--g-min"
            help = "Minimal g"
            arg_type = Float64
            default = 0.0
        "--g-max"
            help = "Maximal g"
            arg_type = Float64
            default = 5.0
    end
    return ArgParse.parse_args(s)
end

# Generowanie wartości parametru dla pojedynczego punktu lub siatki
function parameter_values(value, grid, min_value, max_value)
    if grid == 1
        return [value]
    else
        return collect(range(min_value, max_value; length=grid))
    end
end

# ======== MAIN ========

function main()
    args = parse_args()
    # Parametry Hamiltonianu i support operatorów
    J = args["J"]
    J_prime = args["J-prime"]
    Delta = args["delta"]
    Delta_prime = args["delta-prime"]
    omega_0 = args["omega"]
    g = args["coupling"]
    M = args["max-supp"]
    # Parametry siatki
    grid_omega = args["grid-omega"]
    grid_g = args["grid-g"]
    omega_min = args["omega-min"]
    omega_max = args["omega-max"]
    g_min = args["g-min"]
    g_max = args["g-max"]
    # ============================ PRAMETRY DO ZMIANY W KODZIE =============================
    # Długość układu i sektor liczby fermionów
    L = 9
    N_up = 1
    #N_up = :all
    # Parametry czasu i metody Lanczosa
    dt = 0.1
    liczba_krokow = 1000
    t_values = range(0.0; step=dt, length=liczba_krokow+1)
    m = 15
    R = 10
    progress = false
    # Parametry stanów początkowych
    seed = 123
    #seed = rand(1:10^9)
    k_k = 0
    odleglosc = 0
    one_phonon = true
    # ======================================================================================
    # Generowanie wartości parametrów
    omega_values = parameter_values(omega_0, grid_omega, omega_min, omega_max)
    g_values = parameter_values(g, grid_g, g_min, g_max)
    #g_values = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 2.0, 4.0, 6.0]

    println("L = ", L, ", N_up = ", N_up, ", M = ", M)
    println("J = ", J, ", J_prime = ", J_prime)
    println("Delta = ", Delta, ", Delta_prime = ", Delta_prime)
    println("omega_0 = ", omega_values, ", g = ", g_values)
    println("dt = ", dt, ", liczba kroków = ", liczba_krokow)

    # Wczytanie bazy operatorów wygenerowanej dla supportu M
    L_bazy = 2 * M + 2
    plik_bazy = joinpath(FOLDER_BAZY, "operators_ladder_L_$(L_bazy)_M_$(M).data")
    lista_bazy = wczytaj_baze_operatorow(plik_bazy)
    nazwy, grupy = przygotuj_operatory(OPERATORY, L, lista_bazy)
    liczba_operatorow = length(nazwy)

    # Generowanie reprezentantów orbit oraz baz dla wszystkich k
    orbity = gen_orbity_drabiny(L, N_up)
    bazy = [gen_trans_baza_sandvik(L, N_up, k; orbity=orbity) for k in 0:L-1]
    indeksy = [gen_indeks_odwrotny(baza) for baza in bazy]
    wymiary = length.(bazy)
    D = sum(wymiary)
    println("Wymiary sektorów k: ", wymiary)
    println("Wymiar całej przestrzeni Hilberta: ", D)

    # Zapis bazy momentum
    folder = joinpath(@__DIR__, "fun_cor_momentum_data")
    # Kolumny bazy: k, indeks w sektorze, stan fermionowy, stan bozonowy, R_a
    baza_do_zapisu = zeros(Int, D, 5)
    wiersz = 0
    for k in 0:L-1
        for (i, ((state, state_bos), R_a)) in enumerate(bazy[k+1])
            wiersz += 1
            baza_do_zapisu[wiersz, :] = [k, i, state, state_bos, R_a]
        end
    end
    save_data(baza_do_zapisu, folder, "Baza_momentum"; L=L, N_up=N_up)

    # Konkretny stan początkowy
    Psi_0_fermion_bozon = gen_stan_fermion_bozon_k_ms(L, bazy[k_k+1], indeksy[k_k+1];one_phonon=one_phonon, odleglosc=odleglosc)
    
    # Losowy stan z rozkładem Gaussa jeden w całej przestrzeni
    Random.seed!(seed)
    fragmenty_gaussa = []
    for r in 1:R
        Psi_0_gauss = gen_losowy_stan_gaussowski(D)
        # Podział znormalizowanego globalnie stanu Gaussa na sektory k
        fragmenty_realizacji = []
        pierwszy_indeks = 1
        for k in 0:L-1
            ostatni_indeks = pierwszy_indeks + wymiary[k+1] - 1
            push!(fragmenty_realizacji, Psi_0_gauss[pierwszy_indeks:ostatni_indeks])
            pierwszy_indeks = ostatni_indeks + 1
        end
        push!(fragmenty_gaussa, fragmenty_realizacji)
    end

    # Generowanie operatorów raz dla każdego k, niezależnie od omega_0 i g
    operatory_k = []
    for k in 0:L-1
        operatory = generuj_operatory_ms(grupy, L, k, bazy[k+1], indeksy[k+1])
        push!(operatory_k, operatory)
    end

    # Macierze wyników
    total_points = length(omega_values) * length(g_values)
    nt = length(t_values)
    # Kolumny: omega_0, g, Gamma_Q1, Gamma_Q2, ...
    wyniki_komutatorow = zeros(Float64, total_points, 2+liczba_operatorow)
    # Kolumny: omega_0, g, t, Re(C_Q1), Re(C_Q2), ...
    wyniki_konkretny = zeros(Float64, total_points*nt, 3+liczba_operatorow)
    wyniki_gauss = zeros(Float64, total_points*nt, 3+liczba_operatorow)

    # Główna pętla po parametrach
    point = 0
    for omega_0 in omega_values
        for g in g_values
            point += 1
            println("Punkt: ", point, "/", total_points, ", omega_0 = ", omega_0, ", g = ", g)
            tic = time_ns()

            # Do licznia funkcji korealcji po k
            liczniki = zeros(Float64, liczba_operatorow)
            mianowniki = zeros(Float64, liczba_operatorow)
            C_gauss = zeros(ComplexF64, nt, liczba_operatorow)
            C_konkretny = zeros(ComplexF64, nt, liczba_operatorow)
            # Pętla po sektorach momentum, po k
            for k in 0:L-1
                #println("  k = ", k, "/", L-1)
                baza = bazy[k+1]
                indeks_odwrotny = indeksy[k+1]
                operatory = operatory_k[k+1]

                # Generowanie Hamiltonianu w sektorze k
                H = gen_ham_XXZ_z_fononami(L, J, Delta, J_prime, Delta_prime, k, omega_0, g, baza, indeks_odwrotny)

                # KOMUTATOR; Sumowanie składników normy komutatora po sektorach k
                for (a, Q) in enumerate(operatory)
                    licznik, mianownik = skladniki_komutatora_ms(H, Q)
                    liczniki[a] += licznik
                    mianowniki[a] += mianownik
                end

                # Korelacja dla odpowiedniego fragmentu globalnego stanu Gaussa
                for r in 1:R
                    C_gauss .+= licz_korelacje_lanczos(H, operatory, fragmenty_gaussa[r][k+1], t_values; m=m, progress=progress)
                    # Korelacja dla konkretnego stanu w wybranym sektorze k (k_k)
                end
                if k == k_k
                    C_konkretny = licz_korelacje_lanczos(H, operatory, Psi_0_fermion_bozon, t_values; m=m, progress=progress)
                end
            end
            #Podzielenie przez liczbę realizacji
            C_gauss ./= R

            # KOMUTATOR; Norma komutatora po zsumowaniu wszystkich sektorów momentum
            wyniki_komutatorow[point, :] = vcat(omega_0, g, liczniki ./ mianowniki)

            # Zapis części rzeczywistej korelacji
            wiersze = (point-1)*nt+1:point*nt
            parametry_czas = hcat(fill(omega_0, nt), fill(g, nt), t_values)
            # #Brak normalizacji
            #     wyniki_konkretny[wiersze, :] = hcat(parametry_czas, real.(C_konkretny))
            #     wyniki_gauss[wiersze, :] = hcat(parametry_czas, real.(C_gauss))
            #Normalizacja 
                C0_konkretny = real.(C_konkretny[1:1, :])
                C0_gauss = real.(C_gauss[1:1, :])
                # Zabezpieczenie przed dzieleniem przez zero
                C0_konkretny[abs.(C0_konkretny) .< 1e-12] .= 1.0
                C0_gauss[abs.(C0_gauss) .< 1e-12] .= 1.0
                wyniki_konkretny[wiersze, :] = hcat(parametry_czas, real.(C_konkretny) ./ C0_konkretny)
                wyniki_gauss[wiersze, :] = hcat(parametry_czas, real.(C_gauss) ./ C0_gauss)
            println("Elapsed time: ", (time_ns()-tic)/1e9, " s")
        end
    end

    # Parametry w nazwach plików wynikowych
    parametry_pliku = (
        L=L, M=M, N_up=N_up, J=J, Jp=J_prime, d=Delta, dp=Delta_prime,
        wmin=first(omega_values), wmax=last(omega_values),
        gmin=first(g_values), gmax=last(g_values),
    )
    parametry_czasu = (tmin=first(t_values), tmax=last(t_values))

    # Zapis wyników bez nagłówków
    save_data(wyniki_komutatorow, folder, "Tr_komutatorow_ms";
        parametry_pliku...)
    save_data(wyniki_konkretny, folder, "Korelacje_Lanczos_fermion_bozon";
        parametry_pliku..., parametry_czasu..., nk=k_k, r=odleglosc, phonon=one_phonon)
    save_data(wyniki_gauss, folder, "Korelacje_Lanczos_gauss";
        parametry_pliku..., parametry_czasu..., R=R, seed=seed)
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end
