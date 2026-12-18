# Symplectic integration
There is a class of methods for numerically integrating Hamilton's equations specifically; they are called symplectic integration schemes. Unlike the numerical integration schemes we have previously covered, symplectic integration schemes are designed to specifically keep the Hamiltonian unchanged over time. Other numerical integration techniques when applied to Hamilton's equations with small step sizes or low error tolerances will largely leave the Hamiltonian unchanged in the short-term, simply because the differential equation itself keeps the Hamiltonian unchanged. Over the long-term small errors from approximating the solution with these schemes can accumulate to markedly change the Hamiltonian, however.

One symplectic integration scheme is called symplectic Euler. In it, we increment momentum (or angular velocity, if one prefers to work with Equation \eqref{simppen} instead of the Hamiltonian version) first and position second. When we increment position, we use the momentum for our next time step. For a simple pendulum, we could use:
\begin{align*}
\dot{\theta}_{i+1} &= \dot{\theta}_i + h \left(-\frac{g}{l} \cos(\theta_i)\right) \\
\theta_{i+1} &= \theta_i + h \dot{\theta}_{i+1}.
\end{align*}
You may be wondering what is different from the regular Euler's method? In regular Euler's method, we would use $\theta_{i+1}=\theta_i + h\dot{\theta}_i$. 

\codelisting{symplecticeuler}{Symplectic Euler's method applied to Equation \eqref{simppen}.}{./code/symplecticeuler}{fidello/code/symplecticeuler.jl}

\figure{symplecticeulerplot}{right}{100%}{/pendulum_symplectic_euler.svg}{Simple pendulum-related plots; simulation performed using symplectic Euler's method.}