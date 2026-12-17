@def hassim=false;
@def title="Numerical solution methods for partial differential equations — Differential equations — Fidello"
@def mintoclevel=1

The methods for numerically integrating partial differential equations (PDEs) tend to be more complex than those for solving ODEs due to the added complexity of needing to work with more than one independent variable. The finite difference, finite element, spectral and spectral element methods can be applied directly to PDEs, especially linear PDEs. Although the matrices become more complex when we add additional independent variables. Further, some of the other methods used to numerically integrate PDEs utilize ODE methods in some way. For instance, the code in Code Listing \coderef{heat} solves the heat equation by approximating spatial derivatives using the fast Fourier transform and its inverse and then integrates on time using RKF45. 

\toc
\includemd{fidello/03-de/g-pde/i-heat-equation.md}
\includemd{fidello/03-de/g-pde/i1-findiff.md}
\includemd{fidello/03-de/g-pde/i2-chebyshev.md}

---

← [Fourier transform](/fidello/03-de/f-fourier/) | [Differential equations](/fidello/03-de/) | [Newton-Kantorovich method](/fidello/03-de/h-newton-kantorovich/) →
