## Special relativity
As previously mentioned, in special relativity we can make relativistic corrections to kinetic energy in our Lagrangian and Hamiltonians. Namely, we can define it as:

\begin{align*}
T(v) &= \dfrac{mc^2}{\sqrt{1-\dfrac{v^2}{c^2}}} - mc^2 \\
&= mc^2\left(\dfrac{1}{\sqrt{1-\dfrac{v^2}{c^2}}}-1\right).
\end{align*}

The metric tensor used in special relativity in Cartesian coordinates is the Minkowski metric:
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
Where $ds$ is the infinitesimal change in proper time, the time that passes for the particle with coordinates $x^{\mu} + dx^{\mu}$. 