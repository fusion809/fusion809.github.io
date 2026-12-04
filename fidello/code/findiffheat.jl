
using Plots

# Parameters
L = 10.0
α = 1.0
T = 10.0

Nx = 1000
hx = L / Nx

# Time-step: choose r <= 0.5 for stability
r = 0.4
ht = r * hx^2 / α

Nt = ceil(Int, T / ht)
ht = T / Nt

x = range(0, L, length=Nx+1)
t = range(0, T, length=Nt+1)

r = α * ht / hx^2


# --------------------------------------------------
# Forward-time, centred-space (FTCS) scheme
# --------------------------------------------------

# Solution matrix: rows correspond to x, columns to t
u = zeros(Float64, Nx+1, Nt+1)

# Initial condition
u[:, 1] .= 90 .* x .* (10 .- x);

# Boundary conditions
u[1, :] .= 0.0
u[end, :] .= 0.0

# Time integration
for j in 1:Nt
    for i in 2:Nx
        u[i, j+1] = u[i, j] +
            r * (u[i+1, j] - 2u[i, j] + u[i-1, j])
    end
end

# --------------------------------------------------
# Select plotting backend
# --------------------------------------------------

import Plots

# Select PythonPlot backend
Plots.pythonplot()

# Select time steps and subsample spatial grid for 3D surface rendering
indices = 1:100:Nt+1
x_indices = 1:10:Nx+1

# Transpose solution matrix:
# rows correspond to time, columns correspond to space
Z = permutedims(u[x_indices, indices])

# 3D surface plot
Plots.gr()
p = Plots.surface(
    x[x_indices],
    t[indices],
    Z,
    xlabel = "x",
    ylabel = "t",
    zlabel = "u(x,t)",
    colorbar = true,
    camera = (45, 30),
    size = (1100, 850),
    c = :viridis,
    legend = false
)

display(p)

Plots.savefig(p, "heat_equation_surface.png")