
#!/usr/bin/env julia

using Printf

# ============================================================
# Parameters
# ============================================================

g = 9.81       # Gravitational acceleration (m/s²)
l = 1.0        # Pendulum length (m)
m = 1.0        # Bob mass (kg)

dt = 0.001     # Time step (s)
t_end = 10.0   # Simulation duration (s)

# Initial conditions
θ₀ = 0.0       # Initial angular displacement (rad)
ω₀ = 0.0       # Initial angular velocity (rad/s)

# ============================================================
# Time integration: kick-drift symplectic Euler
# ============================================================

nsteps = round(Int, t_end / dt)

t = collect(range(0.0, step=dt, length=nsteps + 1))
θ = zeros(Float64, nsteps + 1)
ω = zeros(Float64, nsteps + 1)
E = zeros(Float64, nsteps + 1)

θ[1] = θ₀
ω[1] = ω₀

# Hamiltonian:
#
# H = 1/2 m l² ω² + m g l sin(θ)
#
# The potential energy is defined to be zero at θ = 0.

function hamiltonian(θ, ω)
    return 0.5 * m * l^2 * ω^2 + m * g * l * sin(θ)
end

E[1] = hamiltonian(θ[1], ω[1])

for n in 1:nsteps
    # Kick: update angular velocity using the old angle.
    ω[n + 1] = ω[n] - dt * (g / l) * cos(θ[n])

    # Drift: update angle using the new angular velocity.
    θ[n + 1] = θ[n] + dt * ω[n + 1]

    E[n + 1] = hamiltonian(θ[n + 1], ω[n + 1])
end

# ============================================================
# SVG plotting
# ============================================================

function save_pendulum_svg(filename, t, θ, ω, E)

    # --------------------------------------------------------
    # Canvas and layout
    # --------------------------------------------------------

    width = 1250
    height = 850

    left = 105
    right = 1050

    panel_height = 190
    panel_gap = 65
    top = 100

    xmin, xmax = extrema(t)

    # --------------------------------------------------------
    # Coordinate transformations
    # --------------------------------------------------------

    function X(x)
        return left + (x - xmin) / (xmax - xmin) * (right - left)
    end

    function Y(y, ymin, ymax, ytop)
        return ytop + panel_height -
               (y - ymin) / (ymax - ymin) * panel_height
    end

    # --------------------------------------------------------
    # Axis limits
    # --------------------------------------------------------

    function limits(data; include_zero=false)
        lo, hi = extrema(data)

        if include_zero
            lo = min(lo, 0.0)
            hi = max(hi, 0.0)
        end

        span = hi - lo

        if span == 0.0
            span = max(abs(lo), 1.0)
        end

        padding = 0.08 * span

        return lo - padding, hi + padding
    end

    fmt(x) = @sprintf("%.4g", x)

    # --------------------------------------------------------
    # Polyline coordinates
    # --------------------------------------------------------

    function points(x, y, ymin, ymax, ytop)
        return join(
            (
                @sprintf(
                    "%.2f,%.2f",
                    X(xi),
                    Y(yi, ymin, ymax, ytop)
                )
                for (xi, yi) in zip(x, y)
            ),
            " "
        )
    end

    # --------------------------------------------------------
    # Panel definitions
    # --------------------------------------------------------

    panels = [
        (
            θ,
            "Angular displacement",
            "θ (rad)",
            "#1565c0"
        ),
        (
            ω,
            "Angular velocity",
            "dθ/dt (rad/s)",
            "#d32f2f"
        ),
        (
            E,
            "Total energy (Hamiltonian)",
            "H (J)",
            "#388e3c"
        )
    ]

    # --------------------------------------------------------
    # Write SVG
    # --------------------------------------------------------

    open(filename, "w") do io

        print(io, """
        <?xml version="1.0" encoding="UTF-8"?>
        <svg xmlns="http://www.w3.org/2000/svg"
             width="$width"
             height="$height"
             viewBox="0 0 $width $height">

        <style>
            text {
                font-family: sans-serif;
                fill: #222;
            }

            .title {
                font-size: 19px;
                font-weight: bold;
            }

            .axis-label {
                font-size: 15px;
            }

            .tick-label {
                font-size: 12px;
                fill: #444;
            }

            .grid {
                stroke: #dddddd;
                stroke-width: 1;
            }

            .axis {
                stroke: #222;
                stroke-width: 1.5;
            }

            .data {
                fill: none;
                stroke-width: 2;
                stroke-linejoin: round;
                stroke-linecap: round;
            }

            .reference {
                fill: none;
                stroke: #222;
                stroke-width: 1.5;
                stroke-dasharray: 7 5;
            }

            .legend {
                font-size: 13px;
            }
        </style>

        <rect width="100%" height="100%" fill="white"/>

        <text x="$(width / 2)" y="35"
              text-anchor="middle"
              font-size="23"
              font-weight="bold">
            Simple pendulum — symplectic Euler
        </text>
        """)

        # ----------------------------------------------------
        # Draw each panel
        # ----------------------------------------------------

        for (i, (data, title, ylabel, colour)) in enumerate(panels)

            ytop = top + (i - 1) * (panel_height + panel_gap)

            ymin, ymax = limits(
                data;
                include_zero = (i == 3)
            )

            # Centre each panel title over its plotting area.
            panel_centre = (left + right) / 2

            println(io, """
            <text class="title"
                  x="$panel_centre"
                  y="$(ytop - 18)"
                  text-anchor="middle">
                $title
            </text>
            """)

            # Horizontal grid lines and y-axis tick labels
            for j in 0:4
                fraction = j / 4
                yvalue = ymin + fraction * (ymax - ymin)
                ypos = Y(yvalue, ymin, ymax, ytop)

                println(io, """
                <line class="grid"
                      x1="$left" y1="$ypos"
                      x2="$right" y2="$ypos"/>

                <text class="tick-label"
                      x="$(left - 12)"
                      y="$(ypos + 4)"
                      text-anchor="end">
                    $(fmt(yvalue))
                </text>
                """)
            end

            # Vertical grid lines and x-axis tick labels
            for j in 0:5
                fraction = j / 5
                xvalue = xmin + fraction * (xmax - xmin)
                xpos = X(xvalue)

                println(io, """
                <line class="grid"
                      x1="$xpos" y1="$ytop"
                      x2="$xpos" y2="$(ytop + panel_height)"/>

                <text class="tick-label"
                      x="$xpos"
                      y="$(ytop + panel_height + 20)"
                      text-anchor="middle">
                    $(fmt(xvalue))
                </text>
                """)
            end

            # Axes
            println(io, """
            <line class="axis"
                  x1="$left" y1="$ytop"
                  x2="$left" y2="$(ytop + panel_height)"/>

            <line class="axis"
                  x1="$left" y1="$(ytop + panel_height)"
                  x2="$right" y2="$(ytop + panel_height)"/>
            """)

            # Vertical axis label
            label_x = 28
            label_y = ytop + panel_height / 2

            println(io, """
            <text class="axis-label"
                  x="$label_x"
                  y="$label_y"
                  text-anchor="middle"
                  transform="rotate(-90 $label_x $label_y)">
                $ylabel
            </text>
            """)

            # ------------------------------------------------
            # Hamiltonian reference line and legend
            # ------------------------------------------------

            if i == 3

                yzero = Y(0.0, ymin, ymax, ytop)

                println(io, """
                <line class="reference"
                      x1="$left" y1="$yzero"
                      x2="$right" y2="$yzero"/>

                <line class="reference"
                      x1="$(right + 10)" y1="$(ytop + 5)"
                      x2="$(right + 45)" y2="$(ytop + 5)"/>

                <text class="legend"
                      x="$(right + 55)"
                      y="$(ytop + 9)">
                    Exact Hamiltonian = 0 J
                </text>
                """)
            end

            # ------------------------------------------------
            # Data curve
            # ------------------------------------------------

            polyline = points(t, data, ymin, ymax, ytop)

            println(io, """
            <polyline class="data"
                      stroke="$colour"
                      points="$polyline"/>
            """)

        end

        # Shared horizontal axis label
        println(io, """
        <text class="axis-label"
              x="$(left + (right - left) / 2)"
              y="830"
              text-anchor="middle">
            Time (s)
        </text>

        </svg>
        """)

    end

    println("Saved SVG plot to: $filename")
end

# ============================================================
# Export plot
# ============================================================

save_pendulum_svg(
    "pendulum_symplectic_euler.svg",
    t,
    θ,
    ω,
    E
)

# ============================================================
# Numerical summary
# ============================================================

println()
println("Simulation complete.")
@printf("Time steps:                 %d\n", nsteps)
@printf("Time step:                  %.6f s\n", dt)
@printf("Initial angular position:   %.6f rad\n", θ[1])
@printf("Final angular position:     %.6f rad\n", θ[end])
@printf("Initial angular velocity:   %.6f rad/s\n", ω[1])
@printf("Final angular velocity:     %.6f rad/s\n", ω[end])
@printf("Initial Hamiltonian:        %.12f J\n", E[1])
@printf("Final Hamiltonian:          %.12f J\n", E[end])
@printf("Maximum energy deviation:   %.12f J\n",
        maximum(abs.(E .- E[1])))
