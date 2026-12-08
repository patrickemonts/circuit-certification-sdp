using CircuitSDP
using Test
using LinearAlgebra


const OPT = scs()   # tests run without a Mosek licence

@testset "Pauli algebra" begin
    N = 3
    for p in monomials(N, 3), q in monomials(N, 3)
        ph, r = mul(p, q)
        @test dense(p, N) * dense(q, N) ≈ ph * dense(r, N)
    end
    @test diameter(pauli(2 => 'X', 5 => 'Z')) == 3
    @test length(monomials(4, 2)) == 1 + 12 + 6 * 9
    @test length(monomials(4, 2; range = 1)) == 1 + 12 + 3 * 9
end

@testset "Heisenberg picture" begin
    N = 3
    circ = trotter_heisenberg(N; dt = 0.3, steps = 1)
    layer = circ.layers[1]
    Ufull = kron(layer[1].U, Matrix(I, 2, 2))
    for P in monomials(N, 3)
        lhs = Ufull' * dense(P, N) * Ufull
        rhs = sum(c * dense(Q, N) for (Q, c) in heisenberg(P, layer))
        @test lhs ≈ rhs
    end
    # a non-symmetric gate checks the site ordering
    Ug = exp(-im * 0.7 * kron(CircuitSDP.SIGMA[2], CircuitSDP.SIGMA[4]))
    g = Gate(1, 2, Ug)
    for P in monomials(2, 2)
        @test Ug' * dense(P, 2) * Ug ≈ sum(c * dense(Q, 2) for (Q, c) in heisenberg(P, [g]))
    end
end

@testset "simulators agree" begin
    N = 5
    ψ0 = ProductState([(sin(0.3k) * cos(k), sin(0.3k) * sin(k), cos(0.3k)) for k in 1:N])
    # non-symmetric gates to catch index-order mistakes in the MPS code
    Ug = exp(-im * 0.4 * (kron(CircuitSDP.SIGMA[2], CircuitSDP.SIGMA[4]) +
                          0.3 * kron(CircuitSDP.SIGMA[3], CircuitSDP.SIGMA[1])))
    layers = [[Gate(1, 2, Ug), Gate(3, 4, Ug)], [Gate(2, 3, Ug), Gate(4, 5, Ug)]]
    circ = Circuit(N, repeat(layers, 3), collect(0.0:6.0))
    obs = [observable(pauli(k => c)) for k in 1:N for c in "XYZ"]
    push!(obs, observable(pauli(2 => 'X', 3 => 'Y')))
    ex = simulate_exact(circ, ψ0, obs)
    mp, _ = simulate_mps(circ, ψ0, obs)
    @test ex ≈ mp atol = 1e-8
    # dense check of the product state
    v = statevector(ψ0)
    @test all(expectation(v, O) ≈ expectation(ψ0, O) for O in obs)
end

@testset "relaxation" begin
    # full NPA level with no range cut: the relaxation is exact
    N = 3
    circ = trotter_heisenberg(N; dt = 0.4, steps = 2)
    ψ0 = neel(N)
    O = observable(pauli(2 => 'Z'))
    ex = simulate_exact(circ, ψ0, [O])
    rel = relaxation(circ, ψ0; level = 3)
    @test all(rel.open .== 0)
    for t in 1:nlayers(circ)
        lo, hi, _ = bounds(rel, O, t; optimizer = OPT)
        @test lo ≈ ex[t+1] atol = 1e-4
        @test hi ≈ ex[t+1] atol = 1e-4
    end

    # truncated relaxation: the exact value lies in the band
    N = 4
    circ = trotter_heisenberg(N; dt = 0.25, steps = 3)
    ψ0 = neel(N)
    obs = [observable(pauli(2 => 'Z')), observable(pauli(2 => 'Z', 3 => 'Z'))]
    ex = simulate_exact(circ, ψ0, obs)
    rel = relaxation(circ, ψ0; level = 1)
    for t in 1:nlayers(circ), (k, O) in enumerate(obs)
        lo, hi, _ = bounds(rel, O, t; optimizer = OPT)
        @test lo - 1e-6 ≤ ex[t+1, k] ≤ hi + 1e-6
    end
end

@testset "continuous-time limit" begin
    N = 4
    ψ0 = neel(N)
    obs = [observable(pauli(2 => 'Z')), observable(pauli(2 => 'X', 3 => 'X'))]
    T = 1.0
    cont = simulate_continuous(N, ψ0, obs, [T])
    errs = map((0.05, 0.025, 0.0125)) do dt
        circ = trotter_heisenberg(N; dt, steps = round(Int, T / dt))
        maximum(abs.(simulate_exact(circ, ψ0, obs)[end, :] .- cont[1, :]))
    end
    @test errs[3] < 1e-2
    @test errs[1] / errs[2] > 1.7 && errs[2] / errs[3] > 1.7   # first-order Trotter
end

@testset "conservation constraints" begin
    N = 4
    circ = trotter_heisenberg(N; dt = 0.25, steps = 2)
    ψ0 = neel(N)
    H = heisenberg_energy(N)
    @test all(is_conserved(total_spin_squared(N), l) for l in circ.layers)
    @test all(is_conserved(total_spin(N, a), l) for l in circ.layers for a in "XYZ")
    @test !all(is_conserved(H, l) for l in circ.layers)
    @test abs(expectation_squared(ψ0, total_spin(N, 'Z'))) < 1e-12
    @test_throws ErrorException relaxation(circ, ψ0; conserved = [H])
    @test_throws ErrorException relaxation(circ, ψ0; annihilators = [total_spin(N, 'X')])

    obs = [observable(pauli(2 => 'Z')), observable(pauli(2 => 'Z', 3 => 'Z'))]
    ex = simulate_exact(circ, ψ0, obs)
    rel = relaxation(circ, ψ0; level = 1,
                     conserved = Observable[total_spin_squared(N), (total_spin(N, a) for a in "XYZ")...],
                     annihilators = [total_spin(N, 'Z')])
    @test all(rel.extra .> 0)
    for t in 1:nlayers(circ), (k, O) in enumerate(obs)
        lo, hi, _ = bounds(rel, O, t; optimizer = OPT)
        @test lo - 1e-6 ≤ ex[t+1, k] ≤ hi + 1e-6
    end
    # ⟨H⟩ = E0 excludes the true Trotter trajectory
    rel = relaxation(circ, ψ0; level = 1, windows_on = [(H, expectation(ψ0, H), 0.0)])
    _, _, st = bounds(rel, obs[1], 2; optimizer = OPT)
    @test all(s -> s != CircuitSDP.MOI.OPTIMAL, st)
end

@testset "default symmetries" begin
    N = 4
    circ = trotter_heisenberg(N; dt = 0.25, steps = 2)
    sym = default_symmetries(circ, neel(N))
    @test length(sym.conserved) == 4            # S^x, S^y, S^z, W
    @test length(sym.annihilators) == 1         # S^z_tot |Néel⟩ = 0
    @test all(relaxation(circ, neel(N); level = 1).extra .> 0)
    @test all(relaxation(circ, neel(N); level = 1, symmetries = false).extra .== 0)
    # a gate without SU(2) symmetry: only S^z_tot survives (U(1) of the XZ-free gate)
    Ug = exp(-im * 0.3 * kron(CircuitSDP.SIGMA[4], CircuitSDP.SIGMA[4]))
    c2 = Circuit(N, [[Gate(1, 2, Ug), Gate(3, 4, Ug)]], [0.0, 1.0])
    s2 = default_symmetries(c2, neel(N))
    @test length(s2.conserved) == 1 && length(s2.annihilators) == 1
end

@testset "Pauli noise" begin
    # channel transfer eigenvalues against dense matrices
    N = 2
    ch = PauliChannel([pauli(1 => 'X'), pauli(1 => 'Z', 2 => 'Y')], [0.1, 0.07])
    for P in monomials(N, 2)
        Pm = dense(P, N)
        img = (1 - 0.17) * Pm + 0.1 * dense(pauli(1 => 'X'), N) * Pm * dense(pauli(1 => 'X'), N) +
              0.07 * dense(pauli(1 => 'Z', 2 => 'Y'), N) * Pm * dense(pauli(1 => 'Z', 2 => 'Y'), N)
        @test img ≈ fidelity(ch, P) * Pm
    end
    @test fidelity(depolarizing(1, 0.3)[1], pauli(1 => 'Y')) ≈ 1 - 4 * 0.3 / 3

    # noise after every Trotter step only
    circ = trotter_heisenberg(4; dt = 0.25, steps = 3, noise = depolarizing(4, 0.1))
    @test [isempty(n) for n in circ.noise] == [true, false, true, false, true, false]
    @test_throws ErrorException simulate_exact(circ, neel(4), [observable(pauli(1 => 'Z'))])

    # trajectories reproduce the density matrix within statistical error
    obs = [observable(pauli(2 => 'Z')), observable(pauli(2 => 'X', 3 => 'X'))]
    ρvals = simulate_density(circ, neel(4), obs)
    m, se = simulate_trajectories(circ, neel(4), obs; ntraj = 400)
    @test all(abs.(m .- ρvals) .≤ 5 .* se .+ 1e-10)

    # full level: the relaxation is exact also with noise
    N = 3
    circ = trotter_heisenberg(N; dt = 0.4, steps = 2, noise = depolarizing(N, 0.1))
    O = observable(pauli(2 => 'Z'))
    ex = simulate_density(circ, neel(N), [O])
    rel = relaxation(circ, neel(N); level = 3)
    for t in 1:nlayers(circ)
        lo, hi, _ = bounds(rel, O, t; optimizer = OPT)
        @test lo ≈ ex[t+1] atol = 1e-4
        @test hi ≈ ex[t+1] atol = 1e-4
    end

    # truncated relaxation with noise and default symmetries contains the true value
    N = 4
    for noise in (depolarizing(N, 0.05), dephasing(N, 0.05))
        circ = trotter_heisenberg(N; dt = 0.25, steps = 2, noise)
        ex = simulate_density(circ, neel(N), obs)
        rel = relaxation(circ, neel(N); level = 1)
        for t in 1:nlayers(circ), (k, O) in enumerate(obs)
            lo, hi, _ = bounds(rel, O, t; optimizer = OPT)
            @test lo - 1e-6 ≤ ex[t+1, k] ≤ hi + 1e-6
        end
    end
    # annihilator survives dephasing, not depolarizing
    @test length(default_symmetries(trotter_heisenberg(4; steps = 1, noise = dephasing(4, 0.1)), neel(4)).annihilators) == 1
    @test isempty(default_symmetries(trotter_heisenberg(4; steps = 1, noise = depolarizing(4, 0.1)), neel(4)).annihilators)
    @test_throws ErrorException relaxation(trotter_heisenberg(4; steps = 1, noise = depolarizing(4, 0.1)), neel(4);
                                           symmetries = false, annihilators = [total_spin(4, 'Z')])
end

@testset "pre-noise positivity" begin
    N = 4
    obs = [observable(pauli(2 => 'Z')), observable(pauli(2 => 'Z', 3 => 'Z'))]
    circ = trotter_heisenberg(N; dt = 0.25, steps = 3, noise = depolarizing(N, 0.1))
    ex = simulate_density(circ, neel(N), obs)
    with = relaxation(circ, neel(N); level = 1)
    without = relaxation(circ, neel(N); level = 1, prenoise_psd = false)
    @test summary_stats(with).prenoise_blocks == 3          # one per Trotter step
    @test summary_stats(without).prenoise_blocks == 0
    for t in 1:nlayers(circ), (k, O) in enumerate(obs)
        lo, hi, _ = bounds(with, O, t; optimizer = OPT)
        lo0, hi0, _ = bounds(without, O, t; optimizer = OPT)
        @test lo - 1e-6 ≤ ex[t+1, k] ≤ hi + 1e-6             # still valid
        @test lo ≥ lo0 - 1e-5 && hi ≤ hi0 + 1e-5             # never looser
    end
    # λ_P = 0 (fully depolarizing single-site channel) is rejected
    c0 = trotter_heisenberg(N; dt = 0.25, steps = 1, noise = depolarizing(N, 0.75))
    @test_throws ErrorException relaxation(c0, neel(N); level = 1)
    @test relaxation(c0, neel(N); level = 1, prenoise_psd = false) isa CircuitRelaxation
end

@testset "model reuse and warm start" begin
    N = 4
    circ = trotter_heisenberg(N; dt = 0.25, steps = 2, noise = depolarizing(N, 0.05))
    O = observable(pauli(2 => 'Z', 3 => 'Z'))
    cold = relaxation(circ, neel(N); level = 1)
    warm = relaxation(circ, neel(N); level = 1)
    for t in 1:nlayers(circ)
        lo, hi, _ = bounds(cold, O, t; optimizer = OPT)
        lw, hw, _ = bounds(warm, O, t; optimizer = OPT, warmstart = true)
        @test lw ≈ lo atol = 1e-5
        @test hw ≈ hi atol = 1e-5
    end
    # the model is reused: one optimizer, still attached after all solves
    @test CircuitSDP.MOI.Utilities.state(CircuitSDP.JuMP.backend(warm.model)) == CircuitSDP.MOI.Utilities.ATTACHED_OPTIMIZER
end

@testset "half-closed constraints" begin
    # spectral_interval against dense diagonalisation, and the norm bound contains it
    terms = [(0.3, pauli(1 => 'X', 2 => 'Z')), (-0.2, pauli(2 => 'Y')), (0.5, pauli(1 => 'Z', 3 => 'Z'))]
    H = sum(c * dense(Q, 3) for (c, Q) in terms)
    ev = eigvals(Hermitian(H))
    lo, hi = spectral_interval(terms)
    @test lo ≈ ev[1] && hi ≈ ev[end]
    nlo, nhi = spectral_interval(terms; maxsites = 0)
    @test nhi ≈ 1.0 && nlo ≈ -1.0
    @test spectral_interval(Tuple{Float64,Pauli}[]) == (0.0, 0.0)

    # valid and never looser than dropping the open constraints, with and without noise
    N = 4
    obs = [observable(pauli(2 => 'Z', 3 => 'Z'))]
    for noise in (nothing, depolarizing(N, 0.05))
        circ = noise === nothing ? trotter_heisenberg(N; dt = 0.25, steps = 2) :
                                   trotter_heisenberg(N; dt = 0.25, steps = 2, noise)
        ex = noise === nothing ? simulate_exact(circ, neel(N), obs) : simulate_density(circ, neel(N), obs)
        rels = Dict(r => relaxation(circ, neel(N); level = 1, remainder = r) for r in (:none, :norm, :spectral))
        @test sum(summary_stats(rels[:spectral]).halfclosed) == sum(summary_stats(rels[:none]).open) > 0
        @test sum(summary_stats(rels[:none]).halfclosed) == 0
        for t in 1:nlayers(circ), (k, O) in enumerate(obs)
            b = Dict(r => bounds(rels[r], O, t; optimizer = OPT) for r in keys(rels))
            for r in (:norm, :spectral)
                lo, hi, _ = b[r]
                @test lo - 1e-6 ≤ ex[t+1, k] ≤ hi + 1e-6                     # still valid
                @test lo ≥ b[:none][1] - 1e-5 && hi ≤ b[:none][2] + 1e-5     # never looser
            end
            @test b[:spectral][1] ≥ b[:norm][1] - 1e-5 && b[:spectral][2] ≤ b[:norm][2] + 1e-5
        end
    end
    @test_throws ErrorException relaxation(trotter_heisenberg(N; steps = 1), neel(N); remainder = :bogus)
end
