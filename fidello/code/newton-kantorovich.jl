
using LinearAlgebra
using DataFrames
using Plots, QuadGK, LaTeXStrings

# Parameters
N = 40
gravity = 9.81
l = 1.0

α = gravity / l
# Integrand
f(θ) = 1 / sqrt(- sin(θ))

# Numerical integration
int, _ = quadgk(f, -π, 0)

# Period
T = 2 * sqrt(l / (2gravity)) * int
tf = T;

# Newton iteration parameters
tol = 1e-12
maxiter = 50

# Chebyshev-Lobatto extrema grid (ascending order)
x = -cos.(π .* (0:N) ./ N)

# Map to the time interval [0, T]
t = (tf / 2) .* (1 .+ x)

# Chebyshev differentiation matrix
c = [2.0; ones(N-1); 2.0] .* (-1.0).^(0:N)

X = repeat(x, 1, N+1)
dX = X - X'

D = (c * (1 ./ c)') ./ (dX + LinearAlgebra.I)
D -= Diagonal(vec(sum(D, dims=2)))

# Differentiation matrices with respect to time
Dt = (2 / tf) .* D
D2t = Dt * Dt

# Initial approximation
θ = -(π / 2) .* (1 .- cos.(2π .* t ./ T) )

# Newton-Kantorovich iteration
let converged = false
    for n in 1:maxiter

        # Residual of the nonlinear differential equation
        F = D2t * θ + α .* cos.(θ)

        # Jacobian of the nonlinear system
        J = D2t - Diagonal(α .* sin.(θ))

        # Right-hand side of Newton correction equation
        rhs = -F

        # Initial condition: Δ(0) = -θ_n(0)
        J[1, :] .= 0.0
        J[1, 1] = 1.0
        rhs[1] = -θ[1]

        # Initial condition: Δ'(0) = -θ_n'(0)
        J[2, :] = Dt[1, :]
        rhs[2] = -(Dt * θ)[1]

        # Solve for the correction
        Δ = J \ rhs

        # Update approximation
        θ .+= Δ

        # Check convergence
        iteration_error = norm(Δ, Inf)

        println("Iteration $n: correction magnitude = $iteration_error")

        if iteration_error < tol
            converged = true
            println("Newton-Kantorovich iteration converged.")
            break
        end
    end

    if !converged
        @warn "Newton-Kantorovich iteration did not converge."
    end
end

# Interpolate solution to grid with more points to make smoothen plot
NN = 1000;
xx = LinRange(-1, 1, NN+1);
tt = T/2*(xx.+1);
n = 0:N
T = cos.(acos.(x) .* n');
TT = cos.(acos.(xx) .* n');
a = T\θ;
θθ = TT*a;

# Plot angular displacement
p1 = plot(
    tt, θθ,
    xlabel = L"t\ (\mathrm{seconds})",
    ylabel = L"\theta",
    legend=false,
    linewidth = 2
)

savefig(p1, "pendulum_theta.svg")