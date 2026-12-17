@def hassim=false;
@def title="Electromagnetism and Maxwell's equations — Fidello"
@def mintoclevel=1

Given I have covered the differential side of vector calculus, I thought I should provide a brief introduction to Maxwell's equations which utilize divergence and curl. In differential vector form, Maxwell's equations are \cite{nave_maxwell_1999}:

\begin{align*}
\nabla \times \mathbf{E} &= -\frac{\partial \mathbf{B}}{\partial t} \\
\nabla \cdot \mathbf{E} &= \frac{\rho}{\varepsilon} \\
\nabla \times \mathbf{B} &= \mu \mathbf{J} + \mu \varepsilon \frac{\partial \mathbf{E}}{\partial t} \\
\nabla \cdot \mathbf{B} &= 0
\end{align*}
Where $\mathbf{E}$ is a vector representing the electric field, $\mathbf{B}$ is a vector representing the magnetic field, $\mathbf{J}$ is the electric current density vector, $\rho$ is the electric charge density, $\varepsilon$ is the dielectric permittivity and $\mu$ is the magnetic permeability. 

In integral form, they are \cite{nave_maxwell_1999}:
\begin{align*}
\oint_S \mathbf{E} \cdot d\mathbf{r} &= -\dfrac{d\phi_B}{dt} \\
\iint_S \mathbf{E} \cdot d\mathbf{S} &= \dfrac{q}{\varepsilon} \\
\oint_S \mathbf{B} \cdot d\mathbf{r} &= \mu i + \mu \varepsilon \dfrac{\partial}{\partial t} \iint_S \mathbf{E} \cdot d\mathbf{S} \\
\iint_S \mathbf{B} \cdot d\mathbf{S} &= 0.
\end{align*}
Where $i$ is electric current and $q$ is electric charge.

\toc
\includemd{fidello/09-maxwell/i-waves.md}

---

← [Hamilton-Jacobi equation](/fidello/08-hjacobi/) | [Table of contents](/fidello/) | [Connections](/fidello/10-connect/) →
