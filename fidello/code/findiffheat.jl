
using LinearAlgebra
using SparseArrays
using Plots

# --------------------------------------------------
# Parameters
# --------------------------------------------------

L = 10.0
α = 1.0
T = 10.0

Nx = 100
Nt = 1000

hx = L / Nx
ht = T / Nt

r = α * ht / hx^2

x = range(0, L, length=Nx+1)
t = range(0, T, length=Nt+1)

println("r = ", r)

# --------------------------------------------------
# Initial condition
# --------------------------------------------------

u0 = 90 .* x .* (L .- x)

# --------------------------------------------------
# Unknowns
#
# Interior spatial points only
# Time levels 1,...,Nt
# --------------------------------------------------

n = Nx - 1
m = Nt

# Each time level has n unknowns
# Vector ordering:
# [u₁¹, ..., uₙ¹, u₁², ..., uₙ², ...]
#
# --------------------------------------------------
# Construct sparse matrix
# --------------------------------------------------

A = spzeros(n*m, n*m)

b = zeros(n*m)

# First-order forward difference for first time step
# (u¹ - u⁰)/ht = α Dxx u⁰

for i in 1:n

    row = i

    A[row, i] = 1.0

    b[row] = u0[i+1] +
        r * (u0[i] - 2u0[i+1] + u0[i+2])

end

# --------------------------------------------------
# Centred time differences for subsequent steps
# --------------------------------------------------

for j in 2:Nt

    for i in 1:n

        row = (j-1)*n + i

        # u_i^(j+1)
        if j < Nt
            A[row, j*n + i] = 1.0
        end

        # u_i^(j-1)
        if j > 2
            A[row, (j-2)*n + i] = -1.0
        else
            b[row] += u0[i+1]
        end

        # Spatial second derivative
        A[row, (j-1)*n + i] = 4r

        if i > 1
            A[row, (j-1)*n + i-1] = -2r
        end

        if i < n
            A[row, (j-1)*n + i+1] = -2r
        end

    end
end

# --------------------------------------------------
# Solve the simultaneous system
# --------------------------------------------------

println("Solving matrix system...")

sol = A \ b

# --------------------------------------------------
# Reconstruct solution matrix
# --------------------------------------------------

u = zeros(Nx+1, Nt+1)

u[:, 1] .= u0

for j in 1:Nt
    u[2:Nx, j+1] .= sol[(j-1)*n+1:j*n]
end

# --------------------------------------------------
# Plot
# --------------------------------------------------

indices = 1:10:Nt+1
x_indices = 1:2:Nx+1

Z = permutedims(u[x_indices, indices])

p = surface(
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

savefig(p, "heat_equation_surface.png")
