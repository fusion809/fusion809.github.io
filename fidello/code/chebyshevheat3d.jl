
using LinearAlgebra

# --------------------------------------------------
# Parameters
# --------------------------------------------------

L = 10.0
α = 1.0
T = 10.0

Nx = 15
Ny = 15
Nz = 15
Nt = 15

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

    D = (c * (1.0 ./ c)') ./
        (dX .+ Matrix{Float64}(I, N+1, N+1))

    D -= Diagonal(vec(sum(D, dims=2)))

    return D, ξ
end

# --------------------------------------------------
# Spatial differentiation matrices
# --------------------------------------------------

Dx, ξx = cheb(Nx)
Dy, ξy = cheb(Ny)
Dz, ξz = cheb(Nz)

# Map [-1,1] onto [0,L]

x = (L / 2) .* (1 .+ ξx)
y = (L / 2) .* (1 .+ ξy)
z = (L / 2) .* (1 .+ ξz)

# Scale differentiation matrices

Dx .*= 2 / L
Dy .*= 2 / L
Dz .*= 2 / L

# Second derivatives

Dxx = Dx * Dx
Dyy = Dy * Dy
Dzz = Dz * Dz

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

# Spatial endpoints:
# index 1     = L
# index N+1   = 0
#
# Initial time:
# index Nt+1  = 0

nsx = Nx - 1
nsy = Ny - 1
nsz = Nz - 1
nt = Nt

DxxI = Dxx[2:Nx, 2:Nx]
DyyI = Dyy[2:Ny, 2:Ny]
DzzI = Dzz[2:Nz, 2:Nz]

DtI = Dt[1:Nt, 1:Nt]

# Coupling to the prescribed initial condition

d0 = Dt[1:Nt, Nt+1]

# --------------------------------------------------
# Construct the initial condition
# --------------------------------------------------

# Interior spatial coordinates

xi = x[2:Nx]
yi = y[2:Ny]
zi = z[2:Nz]

# u(x,y,z,0) = 90*x*(10-x)*y*(10-y)*z*(10-z)

u0 =1/100  .*
     reshape(xi .* (10 .- xi), nsx, 1, 1) .*
     reshape(yi .* (10 .- yi), 1, nsy, 1) .*
     reshape(zi .* (10 .- zi), 1, 1, nsz)

# Vectorise the initial condition.
# Julia's column-major ordering makes x the
# fastest-varying spatial index.

u0vec = vec(u0)

# --------------------------------------------------
# Construct the spatial Laplacian matrix
# --------------------------------------------------

Ix = Matrix{Float64}(I, nsx, nsx)
Iy = Matrix{Float64}(I, nsy, nsy)
Iz = Matrix{Float64}(I, nsz, nsz)

Lx = kron(Iz, kron(Iy, DxxI))

Ly = kron(Iz, kron(DyyI, Ix))

Lz = kron(DzzI, kron(Iy, Ix))

Lap = Lx + Ly + Lz

# Number of interior spatial points

ns = nsx * nsy * nsz

# --------------------------------------------------
# Solve the space-time Sylvester system
#
# The Kronecker system
#     (kron(DtI, Is) - α * kron(It, Lap)) * vec(X) = -kron(d0, u0vec)
# is equivalent to the matrix equation
#     (-α * Lap) * X + X * transpose(DtI) + u0vec * transpose(d0) = 0,
# which avoids forming the dense (ns*nt) × (ns*nt) matrix A.
# --------------------------------------------------

Xmat = sylvester(-α * Lap, Matrix(transpose(DtI)), u0vec * transpose(d0))

# Reshape into the interior solution tensor

X = reshape(Xmat, nsx, nsy, nsz, nt)

# --------------------------------------------------
# Reconstruct the complete solution tensor
# --------------------------------------------------

# Dimensions:
# (Nx+1) × (Ny+1) × (Nz+1) × (Nt+1)

U = zeros(Float64, Nx+1, Ny+1, Nz+1, Nt+1)

# Interior solution at positive time nodes

U[2:Nx, 2:Ny, 2:Nz, 1:Nt] .= X

# Initial condition at t = 0

U[2:Nx, 2:Ny, 2:Nz, Nt+1] .= u0

# All six spatial boundary faces are zero.
# They are already zero because U was initialised
# using zeros(Float64, ...).

# --------------------------------------------------
# Check the residual
# --------------------------------------------------

residual = norm(Xmat * transpose(DtI) - α * (Lap * Xmat) + u0vec * transpose(d0))

println("Number of unknowns: ", length(Xmat))
println("Spatial Laplacian dimensions: ", size(Lap))
println("Linear-system residual: ", residual)

# --------------------------------------------------
# Display the time nodes and solution dimensions
# --------------------------------------------------

println("\nTime nodes:")
display(t)

println("\nSolution tensor dimensions:")
println(size(U))


using Plots
Plots.gr()

using Printf

# --------------------------------------------------
# Animation settings
# --------------------------------------------------

# Number of frames to render.
nframes = 40

# Select temporal indices spanning the entire interval.
time_indices = unique(round.(Int, range(
    1, Nt + 1, length=nframes
)))

# Reverse the spatial coordinates so that they ascend.
xplot = reverse(x)
yplot = reverse(y)
zplot = reverse(z)

# --------------------------------------------------
# Prepare the animation
# --------------------------------------------------

anim = Animation()

# Colour scale shared by every frame.
umin = minimum(U)
umax = maximum(U)

# --------------------------------------------------
# Generate animation frames
# --------------------------------------------------



#!/usr/bin/env julia

using Pkg

# Install GLMakie if it is not already a project dependency.
if !haskey(Pkg.project().dependencies, "GLMakie")
    Pkg.add("GLMakie")
end

import GLMakie
using Printf

GLMakie.activate!()

# ============================================================
# Configuration
# ============================================================

const NUMBER_OF_FRAMES = 200
const FRAME_RATE = 10

const OUTPUT_FILE = "chebyshev_heat_3d.gif"

# Number of points per dimension in the uniform visualisation grid.
const NVIS = 40

# ============================================================
# Barycentric interpolation
# ============================================================

# Compute barycentric weights for arbitrary distinct nodes.

function barycentric_weights(nodes)

    n = length(nodes)
    w = ones(Float64, n)

    for j in 1:n
        for k in 1:n
            if j != k
                w[j] /= nodes[j] - nodes[k]
            end
        end
    end

    w ./= maximum(abs.(w))

    return w
end

# Construct an interpolation matrix:
# P[i,j] interpolates from nodes[j] to targets[i].

function barycentric_matrix(nodes, targets)

    w = barycentric_weights(nodes)

    P = zeros(Float64, length(targets), length(nodes))

    for i in eachindex(targets)

        # Handle a target that coincides with a source node.

        j = findfirst(
            x -> isapprox(
                targets[i], x;
                atol = 1e-12,
                rtol = 1e-12
            ),
            nodes
        )

        if j !== nothing

            P[i, j] = 1.0

        else

            q = w ./ (targets[i] .- nodes)

            P[i, :] .= q ./ sum(q)

        end
    end

    return P
end

# ============================================================
# Interpolation along an arbitrary array dimension
# ============================================================

function interpolate_axis(A, P, dim)

    nd = ndims(A)

    # Move the dimension being interpolated to the first position.

    perm = (dim, (d for d in 1:nd if d != dim)...)

    Ap = permutedims(A, perm)

    # Apply the interpolation matrix.

    taildims = size(Ap)[2:end]

    Bp = reshape(
        P * reshape(Ap, size(Ap, 1), :),
        (size(P, 1), taildims...)
    )

    # Restore the original dimension ordering.

    return permutedims(Bp, invperm(collect(perm)))
end

# ============================================================
# Uniform visualisation grids
# ============================================================

xvis = collect(range(0.0, L, length=NVIS))
yvis = collect(range(0.0, L, length=NVIS))
zvis = collect(range(0.0, L, length=NVIS))

frame_times = collect(
    range(0.0, T, length=NUMBER_OF_FRAMES)
)

# ============================================================
# Construct interpolation matrices
# ============================================================

Px = barycentric_matrix(x, xvis)
Py = barycentric_matrix(y, yvis)
Pz = barycentric_matrix(z, zvis)

Pt = barycentric_matrix(t, frame_times)

# ============================================================
# Interpolate the Chebyshev solution
#
# U has dimensions:
# (Nx+1) × (Ny+1) × (Nz+1) × (Nt+1)
#
# The result has dimensions:
# NVIS × NVIS × NVIS × NUMBER_OF_FRAMES
# ============================================================

println("Interpolating temporal dimension...")

V = interpolate_axis(U, Pt, 4)

println("Interpolating x dimension...")

V = interpolate_axis(V, Px, 1)

println("Interpolating y dimension...")

V = interpolate_axis(V, Py, 2)

println("Interpolating z dimension...")

V = interpolate_axis(V, Pz, 3)

println("Interpolation complete.")

# ============================================================
# Temperature range
# ============================================================

umin = 0.0
umax = maximum(V)

@printf("Minimum temperature: %.8f\n", minimum(V))
@printf("Maximum temperature: %.8f\n", umax)

# ============================================================
# Temperature colour map
# ============================================================

temperature_colormap = [
    GLMakie.RGBAf(1.0, 1.0, 1.0, 1.0),
    GLMakie.RGBAf(0.05, 0.10, 0.80, 1.0),
    GLMakie.RGBAf(0.0, 0.65, 1.0, 1.0),
    GLMakie.RGBAf(0.0, 0.90, 0.45, 1.0),
    GLMakie.RGBAf(1.0, 0.90, 0.0, 1.0),
    GLMakie.RGBAf(1.0, 0.35, 0.0, 1.0),
    GLMakie.RGBAf(0.85, 0.0, 0.0, 1.0)
]

# ============================================================
# GLMakie visualisation
# ============================================================

fig = GLMakie.Figure(size=(1100, 850))

ax = GLMakie.Axis3(
    fig[1, 1],
    aspect = (1, 1, 1),
    xlabel = "x",
    ylabel = "y",
    zlabel = "z",
)

# Initial temperature distribution.

V0 = Array(@view V[:, :, :, 1])

volume_plot = GLMakie.volume!(
    ax,
    (xvis[1], xvis[end]),
    (yvis[1], yvis[end]),
    (zvis[1], zvis[end]),
    V0;
    algorithm = :mip,
    colormap = temperature_colormap,
    colorrange = (umin, umax)
)

# ============================================================
# Colourbar
# ============================================================

GLMakie.Colorbar(
    fig[1, 2],
    volume_plot;
    label = "Temperature u(x,y,z,t)"
)

# ============================================================
# Simulation time display
# ============================================================

time_label = GLMakie.Label(
    fig[2, 1],
    "Simulation time: 0.00";
    tellwidth = false,
    fontsize = 20
)

# ============================================================
# Animation
# ============================================================

GLMakie.record(
    fig,
    OUTPUT_FILE,
    1:NUMBER_OF_FRAMES;
    framerate = FRAME_RATE
) do frame_number

    # Update the temperature volume.

    volume_plot[4] = Array(
        @view V[:, :, :, frame_number]
    )

    # Update the displayed simulation time.

    current_time = frame_times[frame_number]

    time_label.text = @sprintf(
        "Simulation time: %.4f",
        current_time
    )

    @printf(
        "Frame %3d/%d | t = %.4f | Maximum u = %.8f\n",
        frame_number,
        NUMBER_OF_FRAMES,
        current_time,
        maximum(@view V[:, :, :, frame_number])
    )

end

println()
println("Animation written to: ", abspath(OUTPUT_FILE))
