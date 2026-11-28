
#!/usr/bin/env julia

"""
Chebyshev weighted-residual solution of

    u''(x) - x*u(x) = 0,   x ∈ [0, ∞),
    u(0) = Ai(0),          u(∞) = 0.

The rational map x = ℓ(1+t)/(1-t) maps [0,∞] to [-1,1]. The trial
solution is Uₙ(t) = Σ aᵢ Tᵢ(t). The two boundary conditions are imposed
strongly, while the residual is orthogonal to the Chebyshev polynomials
Tⱼ(t), j = 0, …, n-2, in the Chebyshev inner product.

Requires SpecialFunctions.jl for `airyai` (only used to set Ai(0) and to
report an error against the exact solution).
"""

using LinearAlgebra
using SpecialFunctions

"""Values of Tₖ(t), Tₖ'(t), and Tₖ''(t), for k = 0, …, n."""
function chebyshev_tables(t::Float64, n::Int)
    T = zeros(n + 1)
    dT = zeros(n + 1)
    ddT = zeros(n + 1)

    T[1] = 1.0
    if n >= 1
        T[2] = t
        dT[2] = 1.0
    end

    for k in 2:n
        # Array index k+1 corresponds to polynomial degree k.
        T[k + 1] = 2t * T[k] - T[k - 1]
        dT[k + 1] = 2T[k] + 2t * dT[k] - dT[k - 1]
        ddT[k + 1] = 4dT[k] + 2t * ddT[k] - ddT[k - 1]
    end
    return T, dT, ddT
end

"""Evaluate Σₖ a[k+1]Tₖ(t) by Clenshaw recurrence."""
function chebyshev_value(a::AbstractVector, t::Real)
    bkp1 = zero(eltype(a))
    bkp2 = zero(eltype(a))
    for k in length(a):-1:2
        bk = 2t * bkp1 - bkp2 + a[k]
        bkp2, bkp1 = bkp1, bk
    end
    return a[1] + t * bkp1 - bkp2
end

"""
    airy_galerkin(n=32; L=2.0, quadrature_points=max(64, 2n + 8))

Solve for the n+1 Chebyshev coefficients. `L` sets the scale of the
rational compactification; values near the region in which the solution
changes appreciably (order one here) work well.
"""
function airy_galerkin(n::Int = 40; L::Float64 = 10.0,
                       quadrature_points::Int = max(64, 2n + 8))
    n >= 2 || throw(ArgumentError("n must be at least 2"))
    L > 0 || throw(ArgumentError("L must be positive"))
    quadrature_points >= n + 2 || throw(ArgumentError(
        "need at least n + 2 Gauss--Chebyshev points"))

    # A[j+1, i+1] = <T_j|L[T_i]>, j=0,…,n-2.
    A = zeros(n - 1, n + 1)

    # Calculate A_{i,j} using Chebyshev-Gauss quadrature
    for q in 1:quadrature_points
        θ = (q - 0.5) * pi / quadrature_points
        t = cos(θ)
        weight = pi / quadrature_points
        T, dT, ddT = chebyshev_tables(t, n)

        # Op is the transformed, polynomial-coefficient differential operator
        OpT = 1/4L^2*(1 - t)^4 .* ddT .-
             1/2L^2 * (1 - t)^3 .* dT .-
             L * (1 + t)/(1-t) .* T

        for j in 0:(n - 2)
            test = (1-t^2)*T[j + 1]
            @views A[j + 1, :] .+= weight * test .* OpT
        end
    end

    # Append U(-1)=Ai(0) and U(1)=0 to make an (n+1) × (n+1) system.
    system = Matrix{Float64}(undef, n + 1, n + 1)
    system[1:n-1, :] .= A
    system[n, :] .= [(-1.0)^k for k in 0:n]
    system[n + 1, :] .= 1.0

    rhs = vcat(zeros(n - 1), airyai(0.0), 0.0)
    coefficients = system \ rhs

    println("Condition number = ", cond(Matrix(system)))
    return (; coefficients, L, n, quadrature_points)
end

"""Evaluate the rational-Chebyshev approximation at x ≥ 0."""
function value(solution, x::Real)
    x >= 0 || throw(ArgumentError("x must be non-negative"))
    t = isinf(x) ? 1.0 : (x - solution.L) / (x + solution.L)
    return chebyshev_value(solution.coefficients, t)
end

function report(solution)
    points = (0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 12.0)

    println("n = ", solution.n, ", L = ", solution.L,
            ", quadrature points = ", solution.quadrature_points)
    println("\n      x       Galerkin u_n(x)        Ai(x)          absolute error")

    for x in points
        numerical = value(solution, x)
        exact = airyai(x)

        println(rpad(string(x), 8), " ",
                lpad(string(round(numerical, sigdigits=11)), 18), "  ",
                lpad(string(round(exact, sigdigits=11)), 14), "  ",
                abs(numerical - exact))
    end

    grid = range(0.0, 12.0; length=1001)
    max_error = maximum(abs(value(solution, x) - airyai(x)) for x in grid)

    left_bc_error = abs(value(solution, 0.0) - airyai(0.0))
    right_bc_error = abs(value(solution, Inf))

    println("\nmax error on [0,12]: ", max_error)
    println("boundary residuals: |u(0)-Ai(0)| = ", left_bc_error,
            ", |u(∞)| = ", right_bc_error)
end

solution = airy_galerkin()
report(solution)
