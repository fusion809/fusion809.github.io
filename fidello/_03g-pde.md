## Numerical solution methods for partial differential equations
The methods for numerically integrating partial differential equations (PDEs) tend to be more complex than those for solving ODEs due to the added complexity of needing to work with more than one independent variable. The finite difference, finite element, spectral and spectral element methods can be applied directly to PDEs, especially linear PDEs. Although the matrices become more complex when we add additional independent variables. Further, some of the other methods used to numerically integrate PDEs utilize ODE methods in some way. For instance, the code in Code Listing \coderef{heat} solves the heat equation by approximating spatial derivatives using the fast Fourier transform and its inverse and then integrates on time using RKF45. 

### Example: heat equation
Suppose we have the initial and boundary conditions:
\begin{align*}
u(x,0) &= 90x(10-x) \\
u(0,t) &= u(10,t) \\
&= 0.
\end{align*}
For the one-dimensional heat equation Equation \eqref{heat}. We could use a finite difference method-based approach to solving this problem, or we could use a Chebyshev collocation-based approach, or even a hybrid of methods.

#### Finite difference method
Say we used a second-order approximation for the spatial and time derivatives and $u_{i,j}=u(x_i, t_j)$. Let $h_x$ denote the step size in the $x$ direction and $h_t$ denote the step size in the $t$ direction.
\begin{align*}
\dfrac{\partial u}{\partial t} \Big|_{x=x_i, t=t_j} &= \dfrac{u_{i,j+1}-u_{i,j-1}}{2h_t} \\
\dfrac{\partial^2 u}{\partial x^2} \Big|_{x=x_i, t=t_j} &= \dfrac{u_{i+1,j}-2u_{i,j}+u_{i-1,j}}{h_x^2}.
\end{align*}
Hence the heat equation becomes:
\begin{align}
\dfrac{u_{i,j+1}-u_{i,j-1}}{2h_t} &= \alpha \dfrac{u_{i+1,j}-2u_{i,j}+u_{i-1,j}}{h_x^2} \nonumber\\
u_{i,j+1}-u_{i,j-1} &= \dfrac{2\alpha h_t}{h_x^2} (u_{i+1,j}-2u_{i,j}+u_{i-1,j}) \nonumber\\
u_{i,j+1} &= u_{i,j-1} + \dfrac{2\alpha h_t}{h_x^2} (u_{i+1,j}-2u_{i,j}+u_{i-1,j}). \label{leapfrogfindiff}
\end{align}
We can apply Equation \eqref{leapfrogfindiff} iteratively to each temporal (in time) grid point from $j=1$ onwards. Although, at $j=0$, we cannot as we have no $u_{i,j-1}$ value to call on, so we may have to rely on a first-order approximation to the time derivative for this first step. This sort of approach is called a leap frog method. Unfortunately, the heat equation is not well suited to this scheme. I attempted implementing this scheme and it failed to converge. Meaning that it failed to get close to the analytical solution and instead drifted off to wildly impossible values (e.g. $<-1\times 10^6$). So it is actually better to set it up as a matrix equation.

The matrix approach to solving the 1D heat equation based on Equation \eqref{leapfrogfindiff} leads to Code Listing \coderef{findiffheat}. Figure \figref{findiffheat} shows a surface plot of the solution $u(x,t)$ against $x$ and $t$.

\codelisting{findiffheat}{Finite difference method solution to 1D heat equation}{./code/findiffheat}{fidello/code/findiffheat.jl}

\figure{findiffheat}{right}{600px}{/heat_equation_surface.png}{Second-order finite difference method solution to 1D heat equation.}

#### Chebyshev collocation approach
We can also use Chebyshev differentiation matrices to calculate $\dfrac{\partial u}{\partial t}$ and $\dfrac{\partial^2 u}{\partial x^2}$ in terms of grid values and use this to formulate the problem as a matrix problem. A Chebyshev differentiation matrix-based approach to solving this 1D heat equation problem is provided in Code Listing \coderef{chebyshevheat}. Figure \figref{chebyshevheat} shows a surface plot of the solution $u(x,t)$ against $x$ and $t$.

\codelisting{chebyshevheat}{Chebyshev differentiation matrix-based solution to 1D heat equation}{./code/chebyshevheat}{fidello/code/chebyshevheat.jl}

\figure{chebyshevheat}{right}{600px}{/chebyshev_heat_equation_surface.png}{Chebyshev differentiation matrix-based solution to 1D heat equation.}

Alternatively, we can use Chebyshev differentiation matrices to calculate spatial derivatives and integrate on time using an initial value problem ODE scheme such as RKF45.

Solving in higher dimensions can be achieved by simply extending these approaches to additional dimensions. For instance, we can solve the heat equation in 3D using the Chebyshev differentiation matrix-based approached we used to solve the 1D heat equation. Specifically, this is the 3D heat equation:
\begin{align*}
\dfrac{\partial u}{\partial t} &= \alpha\left(\dfrac{\partial^2 u}{\partial x^2} + \dfrac{\partial^2 u}{\partial y^2} + \dfrac{\partial^2 u}{\partial z^2}\right).
\end{align*}
We will solve it with the initial and boundary conditions:
\begin{align*}
u(x, y, z, 0) &= \dfrac{1}{100} x(10-x)y(10-y)z(10-z)
\end{align*}
\begin{align*}
u(0, y, z, t) &= u(10, y, z,t) &&= 0 \\
u(x, 0, z, t) &= u(x, 10, z,t) &&= 0 \\
u(x, y, 0, t) &= u(x, y, 10,t) &&= 0.
\end{align*}
By discretizing in $t$, $x$, $y$ and $z$ coordinates and approximating derivatives using Chebyshev differentiation matrices, we can form a system of equations for the grid point values. Code Listing \coderef{chebyshevheat3d} implements this. 

You may notice that the number of unknowns being solved for is markedly greater than for our two-dimensional partial differential equation and ordinary differential equation solver scripts. This is a product of the additional dimensions of our problem. 

In the $x$, $y$ and $z$ directions we have $n+1$ grid points. Two of these grid points &mdash; those corresponding to the endpoints of the grid &mdash; we do not need to solve for as they pertain to our endpoints where we have our boundary conditions imposed. These leaves $n-1$ grid points for each dimension that we need to solve for. 

So this means that in space we have $(n_x-1)(n_y-1)(n_z-1)$ unknowns to solve for (where $n_x$ is $n$ for the $x$ direction, $n_y$ for the $y$ direction, etc.). As for time, well our initial condition means we do not need to solve for $u$ at $t=0$, so this means we have $n_t$ unknowns to solve for in time. So this means in total we have $(n_x-1)(n_y-1)(n_z-1)n_t$ unknowns to solve for. If $n_x=n_y=n_z=n_t=20$ this gives 137,180 which is approaching the limits of what my PC could store comfortably in RAM.

This was a single linear partial differential equation, too. Imagine the added complexity when we consider coupled systems of nonlinear partial differential equations, such as the primitive equations which are used to model the weather and the Einstein Field Equations of general relativity. It is hardly surprising that these problems are usually solved using supercomputers.

\codelisting{chebyshevheat3d}{Chebyshev differentiation matrix-based solution to 3D heat equation}{./code/chebyshevheat3d}{fidello/code/chebyshevheat3d.jl}

\output{./code/chebyshevheat3d}

Figure \figref{chebyshevheat3d} shows how the heat distribution changes over time. 

\figure{chebyshevheat3d}{right}{600px}{/chebyshev_heat_3d.gif}{Chebyshev differentiation matrix-based solution to the 3D heat equation.}