## Spectral methods
Sturm-Liouville problems also give rise to infinite sets of orthogonal functions that are useful when numerically approximating the solution to other differential equations \cite{boyd_chebyshev_2000}{66-67}. If $\{\phi_i\}$, $i\in \{0,1,2,...\}$ is our orthogonal function set, we assume our solution, $u$, to some ordinary differential equation can be written as:
\begin{align}
u(x) &= \sum_{j=0}^{\infty} a_j \phi_j(x). \label{spectral} 
\end{align}
Methods that approximate the solution to a differential equation over the entire domain of the problem using a single sum of basis functions whose number of terms is equal to the number of grid points like this are called spectral methods. 

After we write our solution as Equation \eqref{spectral}, we discretize our grid into points $x_i$ ($i \in \{0, 1, 2,...,n\}$) and truncate the above series expansion to $j\in \{0, 1, 2, ..., n\}$. What we do next depends on the precise method we are using. 