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
