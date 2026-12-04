
using LinearAlgebra

# --------------------------------------------------
# Parameters
# --------------------------------------------------

L = 10.0
α = 1.0
T = 10.0

Nx = 20
Nt = 20

# --------------------------------------------------
# Chebyshev differentiation matrix
# --------------------------------------------------

function cheb(N)

    if N == 0
        return zeros(1, 1), [1.0]
    end

    ξ = cos.(π .* (0:N) ./ N)

    c = vcat(2.0, ones(N-1), 2.0) .* (-1.0).^(0:N)

    X = repeat(ξ, 1, N+1)
    dX = X - X'

    D = (c * (1.0 ./ c)') ./ (dX .+ Matrix{Float64}(I, N+1, N+1))

    D -= Diagonal(vec(sum(D, dims=2)))

    return D, ξ
end

# --------------------------------------------------
# Spatial differentiation matrix
# --------------------------------------------------

Dx, ξx = cheb(Nx)

# Map [-1,1] onto [0,L]
x = (L / 2) .* (1 .+ ξx)

Dx .*= 2 / L

Dxx = Dx * Dx

# --------------------------------------------------
# Temporal differentiation matrix
# --------------------------------------------------

Dt, ξt = cheb(Nt)

# Map [-1,1] onto [0,T]
t = (T / 2) .* (1 .+ ξt)

Dt .*= 2 / T

# --------------------------------------------------
# Extract interior differentiation matrices
# --------------------------------------------------

# Spatial endpoints are indices 1 and Nx+1.
# The initial time t=0 is index Nt+1.

ns = Nx - 1
nt = Nt

DxxI = Dxx[2:Nx, 2:Nx]
DtI = Dt[1:Nt, 1:Nt]

# Coupling to the prescribed initial condition
d0 = Dt[1:Nt, Nt+1]

# --------------------------------------------------
# Construct the initial condition
# --------------------------------------------------

# u(x,0) = 90x
u0 = 90 .* x[2:Nx] .* (10 .- x[2:Nx]);

# --------------------------------------------------
# Construct the Kronecker-product system
# --------------------------------------------------

Is = Matrix{Float64}(I, ns, ns)
It = Matrix{Float64}(I, nt, nt)

A = kron(DtI, Is) - α * kron(It, DxxI)

# Right-hand side
B = -u0 * transpose(d0)

b = vec(B)

# --------------------------------------------------
# Solve the simultaneous equations
# --------------------------------------------------

uvec = A \ b

# Reshape into the interior solution matrix
X = reshape(uvec, ns, nt)

# --------------------------------------------------
# Reconstruct the complete solution matrix
# --------------------------------------------------

# Rows correspond to spatial points.
# Columns correspond to temporal points.

U = zeros(Float64, Nx+1, Nt+1)

# Interior solution
U[2:Nx, 1:Nt] .= X

# Initial condition
U[2:Nx, Nt+1] .= u0

# Boundary conditions are already zero.

# --------------------------------------------------
# Check the residual
# --------------------------------------------------

residual = norm(A * uvec - b)

println("Number of unknowns: ", length(uvec))
println("Matrix dimensions: ", size(A))
println("Linear-system residual: ", residual)

# --------------------------------------------------
# Display the solution at selected times
# --------------------------------------------------

println("\nTime nodes:")
display(t)

println("\nSolution matrix:")
display(U)

import Plots

# Select PythonPlot backend
Plots.pythonplot()

# --------------------------------------------------
# Prepare spatial and temporal coordinates
# --------------------------------------------------

# Chebyshev nodes descend from L to 0.
# Reverse them so coordinates ascend from 0 to L.

xplot = reverse(x)
tplot = reverse(t)

# --------------------------------------------------
# Prepare solution matrix
# --------------------------------------------------

# Reverse spatial and temporal dimensions of U.
# U has dimensions (Nx+1) × (Nt+1).

Uplot = reverse(reverse(U, dims=1), dims=2)

# Transpose so rows correspond to time
# and columns correspond to space.

Z = permutedims(Uplot)

# --------------------------------------------------
# Generate 3D surface plot
# --------------------------------------------------

p = Plots.surface(
    xplot,
    tplot,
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

# Save plot
Plots.savefig(p, "chebyshev_heat_equation_surface.png")
