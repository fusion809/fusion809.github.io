
#!/usr/bin/env julia

using GLMakie

# ============================================================
# Parameters
# ============================================================

const g = 9.81       # Gravitational acceleration (m/s²)
const l = 1.0        # Pendulum length (m)
const m = 1.0        # Bob mass (kg)

const dt = 0.001     # Time step (s)
const t_end = 10.0   # Simulation duration (s)

# Initial conditions
θ₀ = 0.0
ω₀ = 0.0

# ============================================================
# Hamiltonian
# ============================================================

function energy(θ, p)
    return p^2 / (2m*l^2) + m*g*l*sin(θ)
end

# ============================================================
# Fourth-order Yoshida symplectic integrator
# ============================================================

# Composition coefficients
cbrt2 = 2.0^(1.0/3.0)

w1 = 1.0 / (2.0 - cbrt2)
w0 = -cbrt2 / (2.0 - cbrt2)

# One second-order symplectic kick-drift-kick step
function verlet_step(θ, p, h)

    # Half kick
    p -= 0.5h * m*g*l*cos(θ)

    # Full drift
    θ += h * p / (m*l^2)

    # Half kick
    p -= 0.5h * m*g*l*cos(θ)

    return θ, p
end

# Fourth-order composition
function yoshida_step(θ, p, h)

    θ, p = verlet_step(θ, p, w1*h)
    θ, p = verlet_step(θ, p, w0*h)
    θ, p = verlet_step(θ, p, w1*h)

    return θ, p
end

# ============================================================
# Integration
# ============================================================

nsteps = round(Int, t_end / dt)

t = collect(0:nsteps) .* dt

θ = zeros(nsteps + 1)
ω = zeros(nsteps + 1)
p = zeros(nsteps + 1)
E = zeros(nsteps + 1)

θ[1] = θ₀
ω[1] = ω₀
p[1] = m*l^2*ω₀

E[1] = energy(θ[1], p[1])

for n in 1:nsteps

    θ[n+1], p[n+1] = yoshida_step(
        θ[n], p[n], dt
    )

    ω[n+1] = p[n+1] / (m*l^2)

    E[n+1] = energy(θ[n+1], p[n+1])

end

# ============================================================
# Numerical results
# ============================================================

println("Fourth-order Yoshida symplectic integrator")
println("-------------------------------------------")
println("Pendulum length:       $l m")
println("Gravitational accel.:  $g m/s²")
println("Time step:             $dt s")
println("Simulation duration:  $t_end s")
println()

println("Initial angular position: ", θ[1], " rad")
println("Initial angular velocity: ", ω[1], " rad/s")
println("Initial energy:           ", E[1], " J")
println()

println("Final angular position:   ", θ[end], " rad")
println("Final angular velocity:  ", ω[end], " rad/s")
println("Final energy:             ", E[end], " J")
println("Maximum energy deviation: ",
        maximum(abs.(E .- E[1])), " J")

# ============================================================
# Visualisation
# ============================================================

fig = Figure(size = (1100, 850))

ax1 = Axis(fig[1, 1],
    xlabel = "t (s)",
    ylabel = "θ (rad)",
    title = "Simple pendulum: angular displacement")

lines!(ax1, t, θ, linewidth = 2, label = "θ(t)")
axislegend(ax1)

ax2 = Axis(fig[2, 1],
    xlabel = "t (s)",
    ylabel = "dθ/dt (rad/s)",
    title = "Angular velocity")

lines!(ax2, t, ω, linewidth = 2)

ax3 = Axis(fig[3, 1],
    xlabel = "t (s)",
    ylabel = "Hamiltonian (J)",
    title = "Hamiltonian")

lines!(ax3, t, E, linewidth = 2, label = "H")

hlines!(ax3, [E[1]],
    linestyle = :dash,
    label = "Initial energy")

axislegend(ax3)

save("pendulum_symplectic_yoshida.png", fig)

display(fig)

println("\nPlot saved to pendulum_symplectic_yoshida.png")
