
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
# Symplectic Euler integration
# ============================================================

nsteps = round(Int, t_end / dt)

t = collect(0:nsteps) .* dt

θ = zeros(nsteps + 1)
ω = zeros(nsteps + 1)
E = zeros(nsteps + 1)

θ[1] = θ₀
ω[1] = ω₀

# Hamiltonian (total mechanical energy)
function energy(θ, ω)
    return 0.5 * m * l^2 * ω^2 +
           m * g * l * sin(θ)
end

E[1] = energy(θ[1], ω[1])

# Kick-drift symplectic Euler
for n in 1:nsteps

    # Kick: update angular velocity
    ω[n+1] = ω[n] - dt * (g/l) * cos(θ[n])

    # Drift: update angular displacement
    θ[n+1] = θ[n] + dt * ω[n+1]

    # Calculate total energy
    E[n+1] = energy(θ[n+1], ω[n+1])

end

# ============================================================
# Numerical results
# ============================================================

println("Symplectic Euler: Simple pendulum")
println("----------------------------------")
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

lines!(ax1, t, θ, linewidth = 2,
    label = "θ(t)")
axislegend(ax1)

ax2 = Axis(fig[2, 1],
    xlabel = "t (s)",
    ylabel = "dθ/dt (rad/s)",
    title = "Angular velocity")

lines!(ax2, t, ω, linewidth = 2)

ax3 = Axis(fig[3, 1],
    xlabel = "t (s)",
    ylabel = "Hamiltonian (J)",
    title = "Mechanical energy")

lines!(ax3, t, E,
    linewidth = 2,
    label = "Hamiltonian")

hlines!(ax3, [E[1]],
    linestyle = :dash,
    label = "Initial energy")

axislegend(ax3)

save("pendulum_symplectic_euler.png", fig)

display(fig)

println("\nPlot saved to pendulum_symplectic_euler.png")
