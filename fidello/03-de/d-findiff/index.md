@def hassim=false;
@def title="Finite difference method — Differential equations — Fidello"
@def mintoclevel=1

So far I have covered how we can numerically integrate initial value problems. Solving boundary value problems and other ODEs without initial conditions is often more challenging, and we usually need to construct and solve matrix equations instead. The finite difference method, for example, involves discretizing our grid into a discrete set of equally-spaced points $\{x_i\}$ where $i \in \{0,1,2,...,n\}$. We will call the spacing between points $h$, which is our step size. Hence we can define our grid points as:
\begin{align*}
x_i &= x_0 + hi.
\end{align*}
If we call the subject of our ODE, $u(x)$, then what we do is rewrite the derivatives of $u$ at each grid point in our ODE in terms of the grid-point values of $u$. These derivative approximations are based on Taylor series expansions of $u(x)$ around the grid points. We also construct equations for the grid point values to impose our boundary/other conditions. Then we solve the resulting system of algebraic equations for the grid point values of $u$.

\toc
\includemd{fidello/03-de/d-findiff/i-second-order.md}
\includemd{fidello/03-de/d-findiff/ii-fourth-order.md}
\includemd{fidello/03-de/d-findiff/iii-tenth-order.md}

---

← [Numerical methods for initial value problems](/fidello/03-de/c-numeric/) | [Differential equations](/fidello/03-de/) | [Spectral methods](/fidello/03-de/e-spectral/) →
