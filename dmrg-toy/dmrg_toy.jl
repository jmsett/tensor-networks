# DMRG toy model behind the DMRG animation (5 qubits).
#
# Transverse-field Ising chain, open boundaries:
#     H = -J sum_i Z_i Z_{i+1}  -  h sum_i X_i        (J = 1, h = 1)
#
# Output (JSON, read by the Manim scene that draws the animation):
#   target   |psi_0| of the exact ground state (exact diagonalization, 2^N values)
#   initial  |psi| of the random initial MPS
#   steps    one entry per two-site DMRG update: sweep, bond, half sweep,
#            energy, bond dimensions, |psi| of the current MPS and its
#            relative 2-norm error  min_s ||psi - s psi_0|| / ||psi_0||  (s = +-1,
#            the global sign is physically irrelevant) = sqrt(2 - 2|<psi|psi_0>|)
#
# Basis order: index = binary number s_1 s_2 ... s_N  (s_1 most significant),
# with |0> = Z eigenvalue +1 (ITensor "Qubit" convention).
#
# Run:  julia --project=. dmrg_toy.jl [output.json]
using ITensors, ITensorMPS
using LinearAlgebra, Random

const N = 5
const J = 1.0
const h = 1.0
const MAXDIM = [16, 16, 16]             # full bond dimension from the start: the
                                        # first sweep converges update by update,
                                        # sweeps 2-3 show that it stays converged
const NSWEEPS = length(MAXDIM)

# --- exact ground state (dense 2^N x 2^N = 32 x 32) --------------------------------------
function exact_ground_state()
    Z = [1.0 0.0; 0.0 -1.0]
    X = [0.0 1.0; 1.0 0.0]
    I2 = Matrix(1.0I, 2, 2)
    op_at(ops) = reduce(kron, ops)              # site 1 = most significant bit
    H = zeros(2^N, 2^N)
    for i in 1:N-1
        H .-= J .* op_at([k == i || k == i + 1 ? Z : I2 for k in 1:N])
    end
    for i in 1:N
        H .-= h .* op_at([k == i ? X : I2 for k in 1:N])
    end
    F = eigen(Symmetric(H))
    return F.values[1], F.vectors[:, 1]
end

# --- dense (signed, normalized) state vector of an MPS in the same basis order ----
function statevector(psi::MPS, sites)
    T = contract(psi)                           # one ITensor with all site indices
    A = Array(T, sites...)                      # A[s1, s2, ..., sN], Julia column-major
    v = vec(permutedims(A, N:-1:1))             # -> s1 is the most significant bit
    return v ./ norm(v)
end

amplitudes(psi, sites) = abs.(statevector(psi, sites))

# relative 2-norm error to the exact ground state, minimized over the global sign
relerror(psi, sites, psi0) = sqrt(max(0.0, 2 - 2 * abs(dot(statevector(psi, sites), psi0))))

# --- observer: record the state after every local update -------------------------
mutable struct Recorder <: AbstractObserver
    sites
    psi0::Vector{Float64}
    steps::Vector{Dict{String,Any}}
end

function ITensorMPS.measure!(o::Recorder; kwargs...)
    psi = kwargs[:psi]
    push!(o.steps, Dict(
        "sweep" => kwargs[:sweep],
        "bond" => kwargs[:bond],                 # update acts on sites bond, bond+1
        "half_sweep" => kwargs[:half_sweep],     # 1: left -> right, 2: right -> left
        "energy" => kwargs[:energy],
        "linkdims" => linkdims(psi),
        "amps" => amplitudes(psi, o.sites),
        "rel_error" => relerror(psi, o.sites, o.psi0),
    ))
end

# --- tiny JSON writer (no extra package needed) ----------------------------------
json(x::AbstractString) = "\"" * x * "\""
json(x::Real) = string(round(Float64(x); sigdigits=7))
json(x::Integer) = string(x)
json(x::AbstractVector) = "[" * join(json.(x), ",") * "]"
json(d::AbstractDict) = "{" * join([json(string(k)) * ":" * json(v) for (k, v) in d], ",") * "}"

function main(out)
    Random.seed!(1234)
    E0, psi0 = exact_ground_state()
    sites = siteinds("Qubit", N)

    os = OpSum()
    for i in 1:N-1
        os += -4J, "Sz", i, "Sz", i + 1          # Sz = Z/2  ->  Z Z = 4 Sz Sz
    end
    for i in 1:N
        os += -2h, "Sx", i                       # Sx = X/2
    end
    H = MPO(os, sites)

    psi_init = random_mps(sites; linkdims=2)
    psi0 = psi0 ./ norm(psi0)
    rec = Recorder(sites, psi0, Dict{String,Any}[])
    E, psi = dmrg(H, psi_init; nsweeps=NSWEEPS, maxdim=MAXDIM, cutoff=1e-12,
                  observer=rec, outputlevel=1)

    overlap = abs(dot(amplitudes(psi, sites), abs.(psi0)))
    println("exact E0 = $E0,  DMRG E = $E,  |<psi|psi0>| = $overlap,  updates = $(length(rec.steps))")

    data = Dict(
        "model" => "transverse-field Ising chain, H = -J sum Z_i Z_i+1 - h sum X_i",
        "N" => N, "J" => J, "h" => h, "maxdim" => MAXDIM,
        "exact_energy" => E0, "final_energy" => E, "final_overlap" => overlap,
        "target" => abs.(psi0),
        "initial" => amplitudes(psi_init, sites),
        "initial_rel_error" => relerror(psi_init, sites, psi0),
        "initial_energy" => real(inner(psi_init', H, psi_init) / inner(psi_init, psi_init)),
        "steps" => rec.steps,
    )
    mkpath(dirname(out))
    open(out, "w") do f
        write(f, json(data))
    end
    println("wrote $out")
end

main(length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "output", "dmrg_toy.json"))
