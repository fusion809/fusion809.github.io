@def hassim=false;
@def title="Special relativity — Fidello"
@def mintoclevel=1

As previously mentioned, in special relativity we can make relativistic corrections to kinetic energy in our Lagrangian and Hamiltonians. Namely, we can define it as:

\begin{align*}
T(v) &= \dfrac{mc^2}{\sqrt{1-\dfrac{v^2}{c^2}}} - mc^2 \\
&= mc^2\left(\dfrac{1}{\sqrt{1-\dfrac{v^2}{c^2}}}-1\right).
\end{align*}

The metric tensor used in special relativity in Cartesian coordinates is the Minkowski metric, which is denoted by $\eta_{\mu\nu}$:
\begin{align*}
\eta_{\mu\nu} = \begin{bmatrix}
1 & 0 & 0 & 0 \\
0 & -1 & 0 & 0 \\
0 & 0 & -1 & 0 \\
0 & 0 & 0 & -1
\end{bmatrix}, \hspace{0.1cm} \mu, \nu \in \{0, 1, 2, 3\}.
\end{align*}
Where the $0$ index corresponds to $ct$ where $t$ is time. As for:
\begin{align*}
(x^{\mu}) &= (ct, x, y, z) \\
(dx^{\mu}) &= (cdt, dx, dy, dz).
\end{align*}
Hence:
\begin{align*}
ds^2 &= \eta_{\mu\nu} dx^{\mu} dx^{\nu} \\
&= \eta_{00} dx^0 dx^0 + \eta_{01} dx^0 dx^1 + \eta_{02} dx^0 dx^2 + \eta_{03} dx^0 dx^3 + \eta_{10} dx^1 dx^0 + \eta_{11} dx^1 dx^1 + ... + \eta_{33} dx^3 dx^3 \\
&= c^2 dt^2 - dx^2 - dy^2 - dz^2. 
\end{align*}
Where $ds$ is the infinitesimal change in proper time, the time that passes for the particle with coordinates $x^{\mu} + dx^{\mu}$. The wave equation can be more compactly written using the Minkowski metric. Namely as:
\begin{align}
\eta^{\mu\nu} \dfrac{\partial^2 u}{\partial x^{\mu} \partial x^{\nu}} &= 0. \label{metricwave}
\end{align}
As the Minkowski metric is diagonal and composed of $1$ and $-1$, $\eta^{\mu\nu}=\eta_{\mu\nu}$. We can write $\dfrac{\partial u}{\partial x^\mu} = \partial_{\mu} u$ and $\dfrac{\partial^2 u}{\partial x^\mu \partial x^\nu} = \partial_{\mu} \partial_{\nu} u$. Hence we can rewrite Equation \eqref{metricwave} as:
\begin{align*}
\eta^{\mu\nu} \partial_{\mu} \partial_{\nu} u &= 0. \\
\eta^{00} \dfrac{\partial^2 u}{\partial (x^0)^2} + \eta^{01} \dfrac{\partial^2 u}{\partial x^0 \partial x^1} + \eta^{02} \dfrac{\partial^2 u}{\partial x^0 \partial x^2} + \dots + \eta^{11} \dfrac{\partial^2 u}{\partial (x^1)^2} + \dots + \eta^{22} \dfrac{\partial^2 u}{\partial (x^2)^2} + \dots + \eta^{33} \dfrac{\partial^2 u}{\partial (x^3)^2} &= 0 \\
\dfrac{\partial^2 u}{\partial (ct)^2} - \dfrac{\partial^2 u}{\partial x^2} - \dfrac{\partial^2 u}{\partial y^2} - \dfrac{\partial^2 u}{\partial z^2} &= 0 \\
\dfrac{1}{c^2} \dfrac{\partial^2 u}{\partial t^2} - \Delta u &= 0.
\end{align*}
Interestingly, $\eta^{\mu\nu} \partial_{\mu} \partial_{\nu} u$ can also be written as $\Box u=0$ where $\Box$ is the d'Alembertian operator. We can also shorten $\eta^{\mu\nu} \partial_{\mu} \partial_{\nu} u$ to $\partial^{\nu} \partial_{\nu} u$.

\toc
\includemd{fidello/11-sr/_classical-limit-special-relativity.md}