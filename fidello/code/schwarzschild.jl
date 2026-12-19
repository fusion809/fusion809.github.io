
using DifferentialEquations
using Plots
using Statistics
using Printf

gr()

# ============================================================
# Physical constants
# ============================================================

G = 6.67430e-11
c = 299792458.0
M_sun = 1.98847e30
R_sun = 6.957e8

mu = G * M_sun
r_s = 2mu / c^2

# ============================================================
# Orbital parameters
# ============================================================

a = 2e9
e = 0.0

# Newtonian orbital period
T_orbit = 2pi * sqrt(a^3 / mu)

# Perihelion distance
r0 = a * (1 - e)

# Initial Newtonian tangential velocity
v0 = sqrt(mu * (1 + e) / (a * (1 - e)))

# Schwarzschild metric factor
f0 = 1 - r_s / r0

# Lorentz factor
gamma0 = 1 / sqrt(1 - (v0 / c)^2)

# ============================================================
# Initial conditions
#
# u = [t, r, theta, phi, t', r', theta', phi']
#
# Affine parameter: proper time tau.
# Coordinate t is measured in seconds.
# ============================================================

u0 = [
    0.0,
    r0,
    pi / 2,
    0.0,
    gamma0 / sqrt(f0),
    0.0,
    0.0,
    gamma0 * v0 / r0
]

# ============================================================
# Geodesic equations
# ============================================================

function geodesics!(du, u, p, tau)

    rs, c = p

    t, r, theta, phi = u[1:4]
    td, rd, thetad, phid = u[5:8]

    tdd = -rs / (r * (r - rs)) * td * rd

    rdd = (
        -c^2 * rs * (r - rs) / (2r^3) * td^2
        + rs / (2r * (r - rs)) * rd^2
        + (r - rs) * thetad^2
        + (r - rs) * sin(theta)^2 * phid^2
    )

    thetadd = (
        -2 / r * rd * thetad
        + sin(2theta) / 2 * phid^2
    )

    phidd = (
        -2 / r * rd * phid
        - 2 * cot(theta) * thetad * phid
    )

    du[1] = td
    du[2] = rd
    du[3] = thetad
    du[4] = phid

    du[5] = tdd
    du[6] = rdd
    du[7] = thetadd
    du[8] = phidd

end

# ============================================================
# Perihelion detection
# ============================================================

perihelion_phi = Float64[]

function perihelion_condition(u, tau, integrator)
    return u[6]
end

function perihelion_affect!(integrator)

    if integrator.t > 1.0e3
        push!(perihelion_phi, integrator.u[4])
    end

end

perihelion_callback = ContinuousCallback(
    perihelion_condition,
    perihelion_affect!,
    nothing;
    rootfind = true,
    save_positions = (true, true)
)

# ============================================================
# Solar collision detection
# ============================================================

function solar_collision_condition(u, tau, integrator)
    return u[2] - R_sun
end

function solar_collision_affect!(integrator)
    terminate!(integrator)
end

solar_collision_callback = ContinuousCallback(
    solar_collision_condition,
    solar_collision_affect!,
    solar_collision_affect!;
    rootfind = true,
    save_positions = (true, true)
)

callbacks = CallbackSet(
    perihelion_callback,
    solar_collision_callback
)

# ============================================================
# Numerical integration
# ============================================================

simulation_years = 0.2

tau_end = (
    simulation_years * 365.25 * 86400.0
    * sqrt(f0) / gamma0
)

tau_span = (0.0, tau_end)

parameters = (r_s, c)

problem = ODEProblem(
    geodesics!,
    u0,
    tau_span,
    parameters
)

solution = solve(
    problem,
    Tsit5();
    reltol = 1e-11,
    abstol = 1e-12,
    callback = callbacks,
    saveat = 1.0e4,
    maxiters = 10^8
)

# ============================================================
# Extract orbital coordinates
# ============================================================

r = solution[2, :]
phi = solution[4, :]

x = r .* cos.(phi)
y = r .* sin.(phi)

# Schwarzschild coordinate time, in seconds
simulation_time = solution[1, :]

# ============================================================
# Calculate perihelion precession
# ============================================================

if length(perihelion_phi) >= 2

    angular_advances = diff(perihelion_phi)

    precession_per_orbit = mean(angular_advances .- 2pi)

    orbits_per_century = (
        100 * 365.25 * 86400.0 / T_orbit
    )

    precession_arcsec_century = (
        precession_per_orbit
        * orbits_per_century
        * 180 / pi * 3600
    )

    println("Perihelion precession:")
    println(
        "  Per orbit: ",
        precession_per_orbit * 180 / pi * 3600,
        " arcseconds"
    )

    println(
        "  Per century: ",
        precession_arcsec_century,
        " arcseconds"
    )

else
    println("Insufficient perihelion passages detected.")
end

# ============================================================
# Collision status
# ============================================================

if minimum(r) <= R_sun
    println("The planet collided with the Sun.")
else
    println("The planet did not collide with the Sun.")
end

# ============================================================
# Sun geometry
# ============================================================

sun_angle = range(0, 2pi, length=400)

sun_x = R_sun .* cos.(sun_angle)
sun_y = R_sun .* sin.(sun_angle)

# ============================================================
# Animation generation
# ============================================================

function create_animation(x, y, simulation_time, sun_x, sun_y, r)

    number_of_frames = 200

    frame_indices = unique(round.(Int, range(
        1,
        length(x),
        length=min(number_of_frames, length(x))
    )))

    plot_limit = maximum(r) * 1.05

    # Explicitly create the animation object
    animation = Plots.Animation()

    for i in frame_indices

        current_time = simulation_time[i]

        elapsed_days = current_time / 86400.0
        elapsed_years = current_time / (365.25 * 86400.0)

        timestamp = @sprintf(
            "Simulation time: %.2f days (%.4f years)",
            elapsed_days,
            elapsed_years
        )

        # Create the current frame
        p = Plots.plot(
            x[1:i],
            y[1:i];
            linewidth = 1.5,
            color = :blue,
            label = "Planet trajectory",
            aspect_ratio = :equal,
            xlabel = "x (m)",
            ylabel = "y (m)",
            title = "Planetary orbit around the Sun\n$timestamp",
            titlefontsize = 12,
            legend = :topright,
            xlims = (-plot_limit, plot_limit),
            ylims = (-plot_limit, plot_limit),
            size = (900, 900)
        )

        # Draw the Sun at its actual radius
        Plots.plot!(
            p,
            sun_x,
            sun_y;
            seriestype = :shape,
            fillcolor = :orange,
            fillalpha = 1.0,
            linecolor = :orange,
            label = "Sun (actual radius)"
        )

        # Current planetary position
        Plots.scatter!(
            p,
            [x[i]],
            [y[i]];
            markersize = 4,
            color = :blue,
            label = "Planet"
        )

        # Explicitly append the completed frame
        Plots.frame(animation, p)

    end

    return animation

end

# ============================================================
# Generate and save GIF
# ============================================================

animation = create_animation(
    x,
    y,
    simulation_time,
    sun_x,
    sun_y,
    r
)

Plots.gif(
    animation,
    "schwarzschild.gif";
    fps = 30
)