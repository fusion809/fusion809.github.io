
#!/usr/bin/env julia

using Plots

# ============================================================
# Parameters
# ============================================================

g = 9.81       # Gravitational acceleration (m/s²)
l = 1.0        # Pendulum length (m)
m = 1.0        # Bob mass (kg)

dt = 0.001     # Time step (s)
t_end = 10.0   # Simulation duration (s)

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
            Simple pendulum — Yoshida 4th-order integrator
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
    "pendulum_symplectic_yoshida.svg",
    t,
    θ,
    ω,
    E
)