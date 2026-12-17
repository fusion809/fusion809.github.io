@def hassim=false;
@def title="Spectral methods — Differential equations — Fidello"
@def mintoclevel=1

Sturm-Liouville problems also give rise to infinite sets of orthogonal functions that are useful when numerically approximating the solution to other differential equations \cite{boyd_chebyshev_2000}{66-67}. If $\{\phi_i\}$, $i\in \{0,1,2,...\}$ is our orthogonal function set, we assume our solution, $u$, to some ordinary differential equation can be written as:
\begin{align}
u(x) &= \sum_{j=0}^{\infty} a_j \phi_j(x). \label{spectral} 
\end{align}
Methods that approximate the solution to a differential equation over the entire domain of the problem using a single sum of basis functions whose number of terms is equal to the number of grid points like this are called spectral methods. 

After we write our solution as Equation \eqref{spectral}, we discretize our grid into points $x_i$ ($i \in \{0, 1, 2,...,n\}$) and truncate the above series expansion to $j\in \{0, 1, 2, ..., n\}$. What we do next depends on the precise method we are using. 

\toc
\includemd{fidello/03-de/e-spectral/i-collocation.md}
\includemd{fidello/03-de/e-spectral/ii-basis.md}
\includemd{fidello/03-de/e-spectral/iii-convergence.md}
\includemd{fidello/03-de/e-spectral/iv-semi-analytical.md}
\includemd{fidello/03-de/e-spectral/v-related.md}
\includemd{fidello/03-de/e-spectral/vi-caveats.md}
\includemd{fidello/03-de/e-spectral/vii-galerkin.md}
\includemd{fidello/03-de/e-spectral/viii-chebyshev.md}
\includemd{fidello/03-de/e-spectral/viv-airy.md}
\includemd{fidello/03-de/e-spectral/viv1-collocation.md}
\includemd{fidello/03-de/e-spectral/viv2-galerkin.md}
\includemd{fidello/03-de/e-spectral/x-eigenvalue.md}

---

← [Finite difference method](/fidello/03-de/d-findiff/) | [Differential equations](/fidello/03-de/) | [Fourier transform](/fidello/03-de/f-fourier/) →
