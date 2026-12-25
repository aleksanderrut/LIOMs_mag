import PauliStrings as ps
using LinearAlgebra
using Printf
using ProgressMeter
using Base.Threads
using DelimitedFiles
using ArgParse

# ======== HAMILTONIAN I HS ========

# Hamiltonian zapisany zgodnie z biblioteką Pauli string
function XXZ_ladder(J::Float64, L::Int, Δ::Float64, Δ_prime::Float64, ω_0::Float64, g::Float64, J_prime::Float64)
  H = ps.Operator(L * 2)

  for l in 1:L
    lp = mod1(l + 1, L)

    H += (J / 2) * ps.string_2d(("S+", l, 1, "S-", lp, 1), L, 2)
    H += (J / 2) * ps.string_2d(("S-", l, 1, "S+", lp, 1), L, 2)
    H += (J * Δ) * ps.string_2d(("Sz", l, 1, "Sz", lp, 1), L, 2)

    H += ω_0 * ps.string_2d(("Sz", l, 2), L, 2)
    H += g * ps.string_2d(("Sz", l, 1, "S+", l, 2), L, 2)
    H += g * ps.string_2d(("Sz", l, 1, "S-", l, 2), L, 2)

    H += (g / 2) * ps.string_2d(("S+", l, 2), L, 2)
    H += (g / 2) * ps.string_2d(("S-", l, 2), L, 2)

    H += (J_prime / 2) * ps.string_2d(("S+", l, 2, "S-", lp, 2), L, 2)
    H += (J_prime / 2) * ps.string_2d(("S-", l, 2, "S+", lp, 2), L, 2)
    H += (J * Δ_prime) * ps.string_2d(("Sz", l, 2, "Sz", lp, 2), L, 2)
    #H += (J_prime * Δ) * ps.string_2d(("Sz", l, 2, "Sz", lp, 2), L, 2)
  end
  
  return ps.OperatorTS{(L, 2), (true, false)}(H) / L
end

# Iloczyn skalarny Hilberta–Schmidta
function hs_product(op1::ps.OperatorTS, op2::ps.OperatorTS)
    return ps.trace_product(ps.dagger(op1), op2) / UInt128(2)^ps.qubitlength(op1)
end

# Norma Hilberta–Schmidta
function hs_norm(op::ps.OperatorTS)
    return sqrt(real(hs_product(op, op)))
end

# ======== BAZA ========

# Mapa z cyfr na opertory; 0 = identity, 1 = S+, 2 = Sz, 3 = S-
symbol_map = Dict(0 => "1", 1 => "S+", 2 => "Sz", 3 => "S-")

# Generowanie wszystkich kombinacji operatorów na jednej nodze
function generate_leg_blocks(M::Int)
    legs = Vector{Int}[]
    for i in 0:4^M-1
        op_list = digits(i, base=4, pad=M)
        push!(legs, op_list)
    end
    return legs
end

# Budowanie operatora na dwóch nogach drabiny
function build_ladder_operator(upper_list::Vector{Int}, lower_list::Vector{Int}, L::Int)
    args = Any[]
    M = length(upper_list)
    # Górna noga
    for x in 1:M
        op = upper_list[x]
        if op != 0 # pomijanie identyczności
            push!(args, symbol_map[op], x, 1)
        end
    end
    # Dolna noga
    for x in 1:M
        op = lower_list[x]
        if op != 0 # pomijanie identyczności
            push!(args, symbol_map[op], x, 2)
        end
    end
    op = ps.string_2d(Tuple(args), L, 2)
    return ps.OperatorTS{(L, 2), (true, false)}(op)
end

# Generowanie i normalizacja bazy operatorów drabiny
function prepare_operator_basis(L::Int, M::Int; tol=1e-12)
    if M < 1 || M > L
        error("Operator dłuższy niż układ lub niepoprawne M")
    end

    ops = ps.OperatorTS[]
    ops_list = []
    ops_list_rows = String[]
    norms = Float64[]
    legs = generate_leg_blocks(M) # Generowanie operatorów na jednej nodze

    # Pętla po obu nogach
    for upper_list in legs
        for lower_list in legs
            # Pominięcie operatorów zaczynających się od pustego szczebla oraz operatora jednostkowego na całej drabinie
            upper_list[1] == 0 && lower_list[1] == 0 && continue
            # Budowanie operatora
            op = build_ladder_operator(upper_list, lower_list, L)

            # Normalizacja Hilberta–Schmidta
            nrm = hs_norm(op)
            if nrm < tol
                continue
            end

            push!(ops, op / nrm) # unormowane operotory 
            push!(norms, nrm) # zapis norm

            # Zapisywanie informacji o operatorze
            push!(ops_list, (upper_list, lower_list)) # tablica dwóch wektorów
            label = join(upper_list) * "|" * join(lower_list)
            push!(ops_list_rows, label) # zapis do czytania 
        end
    end
    println("Generated $(length(ops)) operators")
    return ops, ops_list, ops_list_rows, norms
end

# Zapisywanie bazy operatorów do pliku
function save_operator_labels(filename, ops_list_rows)
    mkpath(dirname(filename))
    open(filename, "w") do io
        for label in ops_list_rows
            println(io, label)
        end
    end
    println("Zapisano bazę operatorów: ", filename)
end

# ======== ZNALEZENIE OMEGI ========

# Obliczanie komutatorów Hamiltonianu z operatorami bazy
function compute_commutators(H::ps.OperatorTS, ops::Vector{ps.OperatorTS})
    comms = Vector{ps.OperatorTS}(undef, length(ops))
    for i in eachindex(ops)
        comms[i] = ps.com(H, ops[i])
    end
    return comms
end

# Obliczanie i diagonalizacja macierzy Liouvillianu
function compute_liouvillian(H::ps.OperatorTS, ops::Vector{ps.OperatorTS})
    # Obliczanie komutatorów
    println("Computing commutators...")
    comms = compute_commutators(H, ops)
    # Tworzenie macierzy Liouvillianu
    N = length(ops)
    liouvillian = zeros(ComplexF64, N, N)
    println("Computing Liouvillian matrix ($N x $N)...")
    # Obliczanie elementów macierzy - wielowątkowe
    @threads :greedy for i in 1:N
        for j in i:N
            liouvillian[i, j] = hs_product(ops[i], comms[j])
            # Uzupełnianie dolnego trójkąta macierzy !
            if i != j
                liouvillian[j, i] = conj(liouvillian[i, j])
            end
        end
    end
    # Diagonalizacja macierzy Liouvillianu
    println("Diagonalizing Liouvillian matrix...")
    L = eigen(Hermitian(liouvillian))

    return L.values, L.vectors, comms 
end

# ======== LIOMS&DS ========

# Obliczanie operatorów prostopadłych do przestrzeni bazy
function compute_perpendicular_operators(ops, comms, omegas, evecs)
    println("Computing perpendicular operators...")
    N = length(ops)
    Q_perp = Vector{ps.OperatorTS}(undef, N)
    #pętla po wszystkich opertorach bazowych po pierwszej dignalizacji
    for alpha in 1:N
        Q = 0.0 * ops[1] # takie śmieszne mnożenie żeby był odpowiedni typ
        comm_Q = 0.0 * comms[1]
        # Budowanie operatora Q oraz jego komutatora z H
        for i in 1:N # druga petla po stanach
            coeff = evecs[i, alpha]
            Q += coeff * ops[i]
            comm_Q += coeff * comms[i] # korzystam tutaj z liniowosci komutatora 
        end
        # Składowa prostopadła
        Q_perp[alpha] = comm_Q - omegas[alpha] * Q
    end

    return Q_perp
end

# Grupowanie operatorów o jednakowych częstościach własnych
function group_omegas(omegas; tol=1e-12)
    grouped_omegas = Float64[]
    grouped_indices = Vector{Int}[]
    # Indeksy częstości uporządkowanych rosnąco
    sorted_indices = sortperm(omegas)

    for alpha in sorted_indices
        omega = omegas[alpha]
        # Utworzenie nowej grupy
        if isempty(grouped_omegas) || abs(omega - grouped_omegas[end]) > tol
            push!(grouped_omegas, omega)
            push!(grouped_indices, [alpha])
        # Dodanie operatora do istniejącej grupy
        else
            push!(grouped_indices[end], alpha)
        end
    end

    # Tworzenie tablicy wynikowej
    N_groups = length(grouped_omegas)
    groups = Matrix{Any}(undef, N_groups, 2)
    for i in 1:N_groups
        groups[i, 1] = grouped_omegas[i]
        groups[i, 2] = grouped_indices[i]
    end
    println("Found $N_groups frequency groups")
    return groups
end

# Obliczanie i diagonalizacja macierzy dla jednej grupy omega
function compute_lambda(Q_perp, groups, group_index::Int)
    omega = groups[group_index, 1] # przepisanie inforamacji z funkcji group omega
    indices = groups[group_index, 2] # -||-
    N = length(indices)
    m_matrix = zeros(ComplexF64, N, N)
    # println("Computing matrix for omega = $omega ($N x $N)...")

    # Obliczanie elementów macierzy - wielowątkowe
    @threads :greedy for i in 1:N
        for j in i:N
            alpha = indices[i]
            alpha_prime = indices[j]
            m_matrix[i, j] = hs_product(Q_perp[alpha], Q_perp[alpha_prime])
            # Uzupełnianie dolnego trójkąta macierzy
            if i != j
                m_matrix[j, i] = conj(m_matrix[i, j])
            end
        end
    end
    # Diagonalizacja macierzy
    println("Diagonalizing matrix for omega = $omega...")
    F = eigen(Hermitian(m_matrix))
    return F.values, F.vectors
end

# ======== OBLICZENIA DLA JEDNEGO PUNKTU ========

function compute_single_point(J, L, Delta, Delta_prime, omega_0, g, J_prime, ops)
    # Generowanie Hamiltonianu
    H = XXZ_ladder(J, L, Delta, Delta_prime, omega_0, g, J_prime)
    # Pierwsza diagonalizacja
    omegas, evecs, comms = compute_liouvillian(H, ops)
    # Obliczanie operatorów prostopadłych
    Q_perp = compute_perpendicular_operators(ops, comms, omegas, evecs)
    # Grupowanie częstości
    groups = group_omegas(omegas)
    # Przygotowanie tablic na końcowe wyniki
    N = length(ops)

    final_omegas = zeros(Float64, N)
    final_lambdas = zeros(Float64, N)
    final_evecs = zeros(ComplexF64, N, N)
    # Druga diagonalizacja osobno dla każdej grupy omega
    for k in 1:size(groups, 1)
        omega = groups[k, 1]
        indices = groups[k, 2]
        lambdas, rotation = compute_lambda(Q_perp, groups, k)
        # Zapisywanie wartości własnych
        final_omegas[indices] .= omega
        final_lambdas[indices] = lambdas
        # Końcowe współczynniki operatorów w pierwotnej bazie
        final_evecs[:, indices] = evecs[:, indices] * rotation
    end
    return final_omegas, final_lambdas, final_evecs, groups
end

# ======== ZAPIS WYNIKÓW ========

# Zapisywanie składowych pojedynczej symetrii dynamicznej
function save_dynamic_symmetry_row(io, omega_0, g, eigenvector, norms; save_squared=false, coeff_sq_tol=1e-4)
    # Kwadraty oryginalnych współczynników
    squared_coeffs = abs2.(eigenvector)
    # Sortowanie malejąco według kwadratów współczynników
    sorted_indices = sortperm(squared_coeffs, rev=true)
    # Zapis parametrów Hamiltonianu
    @printf(io, "%.16e\t%.16e\t", omega_0, g)

    first_saved = true
    for i in sorted_indices
        if squared_coeffs[i] < coeff_sq_tol
            continue
        end
        if !first_saved
            print(io, ";")
        end
        if save_squared
            # Kwadraty współczynników w znormalizowanej bazie
            @printf(io, "%d:%.16e", i, squared_coeffs[i])
        else
            # Współczynniki przeliczone przez normy operatorów
            coeff = eigenvector[i] / norms[i]
            # Zapis współczynnika rzeczywistego lub zespolonego
            if imag(coeff) == 0
                @printf(io, "%d:%+.16e", i, real(coeff))
            else
                @printf(io, "%d:%+.16e%+.16eim", i, real(coeff), imag(coeff))
            end
        end
        first_saved = false
    end
    println(io)
end

# Zapisywanie pełnych wyników pierwszego punktu obliczeniowego
function save_first_point(results_path, file_tag, groups, omegas, lambdas, evecs, order)
    # Grupy częstości własnych
    filename_groups = joinpath(results_path, "omega_groups_$(file_tag).data")
    open(filename_groups, "w") do io
        for k in 1:size(groups, 1)
            for alpha in groups[k, 2]
               @printf(io, "%d\t%.16e\n", alpha, groups[k, 1])
            end
        end
    end
    # Wszystkie wartości własne uporządkowane względem lambda
    filename_evals = joinpath(results_path, "eigenvalues_$(file_tag).data")
    open(filename_evals, "w") do io
        for eig in eachindex(order)
            alpha = order[eig]
            @printf(io, "%d\t%d\t%.16e\t%.16e\n",
                    eig, alpha, omegas[alpha], lambdas[alpha])
        end
    end
    # Wszystkie końcowe wektory własne
    filename_evecs = joinpath(results_path, "eigenvectors_$(file_tag).data")
    writedlm(filename_evecs, view(evecs, :, order), '\t')
    println("Full results of the first point saved.")
end

# Zapisywanie wyników dla konkretnego punktu siatki
function save_point_results(results_path, file_tag, point, omega_0, g, omegas, lambdas, evecs, groups, norms, eig_first, eig_last; coeff_sq_tol=0.0)
    mkpath(results_path)
    # Sortowanie operatorów rosnąco względem lambda
    order = sortperm(lambdas)
    # Pełne wyniki zapisujemy tylko dla pierwszego punktu
    if point == 1
        save_first_point(results_path, file_tag, groups, omegas, lambdas, evecs, order)
        mode = "w"
    else
        mode = "a"
    end
    # Zapis wybranych operatorów
    for eig in eig_first:eig_last
        alpha = order[eig]
        eigenvector = view(evecs, :, alpha)
        filename_sq = joinpath(results_path, "coeff_sq_$(file_tag)_eig$(eig).data")
        filename_coeff = joinpath(results_path, "coeff_$(file_tag)_eig$(eig).data")
        filename_spectrum = joinpath(results_path, "spectrum_$(file_tag)_eig$(eig).data")

        # Zapis kwadratów współczynników
        open(filename_sq, mode) do io
            save_dynamic_symmetry_row(io, omega_0, g, eigenvector, norms; save_squared=true, coeff_sq_tol=coeff_sq_tol)
        end

        # Zapis współczynników przeliczonych przez normy
        open(filename_coeff, mode) do io
            save_dynamic_symmetry_row(io, omega_0, g, eigenvector, norms; save_squared=false, coeff_sq_tol=coeff_sq_tol)
        end

        # Zapis częstości własnej i lambdy
        open(filename_spectrum, mode) do io
            @printf(io, "%.16e\t%.16e\t%.16e\t%.16e\n", omega_0, g, omegas[alpha], lambdas[alpha])
        end
    end
    println("Results saved for omega_0 = $omega_0, g = $g")
end

# ======== PARSER ARGUMENTÓW ========

# przyjmowanie argumnetów z terminala
function parse_args()
    s = ArgParseSettings(description="Compute dynamical symmetries for XXZ ladder")
    @add_arg_table s begin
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
            help = "Maximum operator support"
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
    # Parametry zapisywania wyników
        "--eig-first"
            help = "First eigenvector index to save"
            arg_type = Int
            default = 1
        "--eig-last"
            help = "Last eigenvector index to save"
            arg_type = Int
            default = 1
        "--coeff-sq-tol"
            help = "Minimal squared coefficient to save"
            arg_type = Float64
            default = 0.0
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
    # Parametry modelu
    J = args["J"]
    J_prime = args["J-prime"]
    Delta = args["delta"]
    Delta_prime = args["delta-prime"]
    omega_0 = args["omega"]
    g = args["coupling"]
    M = args["max-supp"]
    L = 2 * M + 2 # L dla bezbieczeństwa odpowiednio długie
    # Parametry siatki
    grid_omega = args["grid-omega"]
    grid_g = args["grid-g"]
    omega_min = args["omega-min"]
    omega_max = args["omega-max"]
    g_min = args["g-min"]
    g_max = args["g-max"]
    # Parametry do zapisu
    eig_first = args["eig-first"]
    eig_last = args["eig-last"]
    coeff_sq_tol = args["coeff-sq-tol"]
    # Wyświetlanie parametrów hamiltoninu i modelu
    println("Parameters:")
    println("J = ", J)
    println("J_prime = ", J_prime)
    println("Delta = ", Delta)
    println("Delta_prime = ", Delta_prime)
    println("M = ", M)
    println("L = ", L)

    # Generowanie wartości parametrów
    omega_values = parameter_values(omega_0, grid_omega, omega_min, omega_max)
    g_values = parameter_values(g, grid_g, g_min, g_max)

    # Generowanie bazy tylko raz
    ops, ops_list, ops_list_rows, norms = prepare_operator_basis(L, M)
    # Sprawdzenie zakresu zapisywanych operatorów
    if !(1 <= eig_first <= eig_last <= length(ops))
        error("Invalid eigenvector index range")
    end

    # Zapisywanie bazy
    base_path = joinpath(@__DIR__, "LIOMS&DS_data")
    basis_path = joinpath(base_path, "bazy")
    filename_basis = joinpath(basis_path, "operators_ladder_L_$(L)_M_$(M).data")
    save_operator_labels(filename_basis, ops_list_rows)
    # Zapisywanie norm operatorów
    filename_norms = joinpath(basis_path, "norms_ladder_L_$(L)_M_$(M).data")
    writedlm(filename_norms, norms)

    # Parametry w nazwach plików wynikowych
    file_tag = "M$(M)_L$(L)_J$(J)_Jp$(J_prime)_d$(Delta)_dp$(Delta_prime)" *
               "_w$(first(omega_values))_$(last(omega_values))_nw$(grid_omega)" *
               "_g$(first(g_values))_$(last(g_values))_ng$(grid_g)" *
               "_ctol$(coeff_sq_tol)"
    results_path = joinpath(base_path, "wyniki")

    # Główna pętla po parametrach
    total_points = length(omega_values) * length(g_values)
    point = 0
    p = Progress(total_points; desc="Computing grid...", showspeed=true)
    for omega_0 in omega_values
        for g in g_values
            point += 1
            println("omega_0 = $omega_0, g = $g")
            tic = time_ns()
            omegas, lambdas, evecs, groups = compute_single_point(J, L, Delta, Delta_prime, omega_0, g, J_prime, ops)
            toc = time_ns()
            println("Elapsed time: ", (toc - tic) / 1e9, " s")
            # Zapisy do tabel, tutaj jest też ukryt zapis jakby był tylko jeden punkt siatki
            save_point_results(results_path, file_tag, point, omega_0, g, omegas, lambdas, evecs, groups, norms, eig_first, eig_last;coeff_sq_tol=coeff_sq_tol)
            next!(p)
        end
    end
    finish!(p)
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end