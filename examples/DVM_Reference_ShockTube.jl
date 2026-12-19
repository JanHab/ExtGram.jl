# Execute with "julia -t auto --project=. examples/DVM_Reference.jl <Kn> <rhoL> <nx> <nu>" to parallelize
const t_start = time()      # wall-clock start, taken before package loading

using Revise
if !endswith(Base.active_project(), "../Project.toml")
    import Pkg; Pkg.activate(".")
end # Runs in environment setup

# 1D-3V BGK shock tube with KitBase.jl (the core of Kinetic.jl),
using KitBase
using Plots
using DelimitedFiles
using Dates

const t_loaded = time()     # packages loaded

# ---------------- case parameters ----------------
const ρL   = parse(Float64, ARGS[2])        # 7.0 or 30.0
const w_velocity = 0.5
const v1_L = 0.0
const v2_L = w_velocity
const v3_L = 0.0
const v1_R = 0.0
const v2_R = 0.0
const v3_R = w_velocity
const ρR   = 1.0
const θ0   = 1.0        # temperature on both sides, θ = T
const Kn   = parse(Float64, ARGS[1])        # 0.2 or 1.0
const tend = 0.3
const x0, x1, nx = -2.0, 2.0, parse(Int, ARGS[3])     # double nx once to check grid convergence
const umax, nu    = 10.0, parse(Int, ARGS[4])         # double nu once to check velocity-grid convergence

# ---- setup: one distribution function, 3D velocity space ----
set = Setup(matter = "gas", case = "shocktube",
            space = "1d1f3v", flux = "kfvs", collision = "bgk", nSpecies = 1,
            interpOrder = 2, limiter = "vanleer", boundary = "fix",
            cfl = 0.5, maxTime = tend)

# K = 0: all three translational directions are resolved, nothing is "internal"; γ stays 5/3
gas = Gas(Kn = Kn, Ma = 0.0, Pr = 1.0, K = 0.0, γ = 5/3,
          ω = 1.0, αᵣ = 1.0, ωᵣ = 0.5, μᵣ = Kn / 2)

# ---- velocity space ----
# c1 needs the wide, fine grid; c2, c3 carry no drift and θ ≤ 1.5, so ±6 with ~32-48 points suffices
ps = PSpace1D(x0, x1, nx, 1)
nv, nw = nu, nu # ? 32, 32 # 64, 64
vs = VSpace3D(-umax, umax, nu, -6.0, 6.0, nv, -6.0, 6.0, nw)

# ---- initial condition: prim = [ρ, v1, v2, v3, λ] ----
primL = [ρL, v1_L, v2_L, v3_L, 1 / (2θ0)]
primR = [ρR, v1_R, v2_R, v3_R, 1 / (2θ0)]
p = (wL = prim_conserve(primL, gas.γ), wR = prim_conserve(primR, gas.γ),
     primL = primL, primR = primR, γ = gas.γ, u = vs.u, v = vs.v, w = vs.w)

fw(x, p) = x < 0.0 ? p.wL   : p.wR          # (ρ, ρv1, ρv2, ρv3, ρE)
bc(x, p) = x < 0.0 ? p.primL : p.primR
ff(x, p) = maxwellian(p.u, p.v, p.w, conserve_prim(fw(x, p), p.γ))   # 3D array
ib = IB1F(fw, ff, bc, p)

ks = SolverSet(set, ps, vs, gas, ib)

# sanity check before trusting anything: must print your τ at ρ = 1, θ = 1
println("τ(ρ=1, θ=1) = ", vhs_collision_time(primR, ks.gas.μᵣ, ks.gas.ω))

# ---------------- time integration ----------------
function run!(ks)
    ctr, face = init_fvm(ks)            # older versions: init_fvm(ks, ks.ps)
    t, res = 0.0, zeros(3)
    while t < ks.set.maxTime
        dt = min(timestep(ks, ctr, t), ks.set.maxTime - t)   # land exactly on tend
        reconstruct!(ks, ctr)           # slopes for interpOrder = 2
        evolve!(ks, ctr, face, dt)
        update!(ks, ctr, face, dt, res)
        t += dt
        println("t = $(round(t, digits=4)), dt = $(round(dt, digits=4)), res = $(round.(res, digits=4))")
    end
    return ctr
end
KitBase.vhs_collision_time(prim::AbstractVector{T}, μᵣ, ω) where {T<:Real} = Kn
println("τ(left) = ", vhs_collision_time(primL, ks.gas.μᵣ, ks.gas.ω), "   τ(right) = ", vhs_collision_time(primR, ks.gas.μᵣ, ks.gas.ω))
methods(KitBase.vhs_collision_time)

const t_solve_start = time()
ctr = run!(ks)
const t_solve = time() - t_solve_start   # init_fvm + time stepping (includes compilation of the first step)

# ---------------- output ----------------
u, v, w, wt = ks.vs.u, ks.vs.v, ks.vs.w, ks.vs.weights     # all 3D arrays
mom(a, b, c, f) = sum(@. u^a * v^b * w^c * f * wt)          # U_{abc}
out = zeros(ks.ps.nx, 10)
for i in 1:ks.ps.nx
    ρ, v1, v2, v3, λ = ctr[i].prim
    θ = 1 / (2λ)
    f = ctr[i].f
    P300 = mom(3,0,0,f) - 3 * v1 * mom(2,0,0,f) + 2 * ρ * v1^3
    P120 = mom(1,2,0,f) - v1 * mom(0,2,0,f)
    p12 = mom(1,1,0,f) - ρ * v1 * v2
    p13 = mom(1,0,1,f) - ρ * v1 * v3
    p23 = mom(0,1,1,f) - ρ * v2 * v3

    # e.g. U500, U320, U140, U122 for the M = 4 closure target
    out[i, :] = [ks.ps.x[i], ρ, v1, v2, v3, θ, ρ * θ, p12, p13, p23]
end
writedlm("out/Reference/bgk_3Vfull_rhoL$(ρL)_Kn$(Kn)_nx$(nx)_nu$(nu).csv", out, ',')

# ---------------- run-time log ----------------
# One row per run is appended to a shared CSV, so a parameter sweep (slurm/reference.py) ends up in one table.
const t_total = time() - t_start
const timing_file = "out/Reference/bgk_3V_runtime.csv"
isfile(timing_file) || open(timing_file, "w") do io
    println(io, "timestamp,rhoL,Kn,nx,nu,nv,nw,nthreads,t_load_s,t_solve_s,t_total_s")
end
open(timing_file, "a") do io
    println(io, join((Dates.format(now(), "yyyy-mm-dd HH:MM:SS"), ρL, Kn, nx, nu, nv, nw, Threads.nthreads(),
                      round(t_loaded - t_start, digits = 2),
                      round(t_solve, digits = 2),
                      round(t_total, digits = 2)), ','))
end
println("run-time: load = $(round(t_loaded - t_start, digits = 2)) s, solve = $(round(t_solve, digits = 2)) s, ",
        "total = $(round(t_total, digits = 2)) s  ->  appended to $timing_file")

