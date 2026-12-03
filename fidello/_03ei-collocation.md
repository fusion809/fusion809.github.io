### Collocation method
The simplest spectral method we can use is called the collocation method. It involves writing a matrix equation for $\mathbf{a}$ (a vector containing $a_j$, the series coefficients) by enforcing that the differential equation holds exactly at an equal number of grid points to the number of terms in our series expansion, $n+1$. Then this equation would be:
\begin{align}
\mathbf{A}\mathbf{a} &= \mathbf{b}. \label{speca}
\end{align}
Where $\mathbf{A}$ would be a square matrix containing values of $T_j$ and other functions that multiply our series coefficients when we substitute Equation \eqref{spectral} into our differential equation. $\mathbf{b}$ would contain any terms in our differential equation that does not involve our series coefficients.  

We can rewrite Equation \eqref{speca} in terms of the grid point values of our solution instead of the series coefficients. Let $\boldsymbol{\phi}$ be a matrix containing $\phi_j(x_i)$ and $\mathbf{u}$ be a vector of $u(x_i)$ values. Then we can write:
\begin{align}
\mathbf{a} &=\boldsymbol{\phi}^{-1} \mathbf{u}.\label{afromu}
\end{align}
We can substitute Equation \eqref{afromu} into Equation \eqref{speca}, yielding:
\begin{align*}
\mathbf{A}\boldsymbol{\phi}^{-1}\mathbf{u} &= \mathbf{b}.
\end{align*}
