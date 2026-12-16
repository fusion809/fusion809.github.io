### Positioning of indices
You may be wondering whether the position of indices (whether they are subscripts or superscripts) is arbitrary. It is not. This brings us to a major strength of tensors, which is that they are easy to transform to new coordinate systems. Subscripts denote covariant components whereas superscripts denote contravariant components. This distinction is relevant when it comes to changing coordinate systems. If we have any tensor from the $y^a$ coordinate system with with can transform its covariant components like this \cite{kay_schaums_1988}{29}:
\begin{align*}
\bar{T}_c &= T_a \dfrac{\partial y^a}{\partial \bar{y}^c}.
\end{align*}
Likewise if the contravariant components can be transformed like this \cite{kay_schaums_1988}{29}:
\begin{align*}
\bar{T}^c &= T^a \dfrac{\partial \bar{y}^a}{\partial y^c}.
\end{align*}
You probably have noticed that we are essentially just multiplying by the Jacobian matrix of the transformation for the covariant components. As for the contravariant components, we are multiplying by the Jacobian of the inverse transformation (the Jacobian we would get if we were changing from $\bar{y}^a$ to $y^a$ coordinates).

For the metric tensor $g_{ab}$, to convert the components from covariant to contravariant, we need to invert the matrix. Hence for polar coordinates:
\begin{align*}
(g^{ab}) &= \begin{bmatrix}
1 & 0 \\
0 & \dfrac{1}{r^2}
\end{bmatrix}.
\end{align*}
For other tensors, we can raise subscript using the inverted metric tensor and lower it using the metric tensor itself. For example:
\begin{align*}
g^{ab} u_b &= u^a \\
g_{ab} x^a &= x_b.
\end{align*}
Due to the fact that $g^{ab}$ is the inverse of $g_{ab}$ we have:
\begin{align*}
g_{ab} g^{bc} &= \delta_a^c.
\end{align*}
Where ${\delta}_a^c$ is the Kronecker delta. It is equal to one if the indices match and zero otherwise and hence the matrix formed by the elements of $\delta_a^c$ is the identity matrix.
Further, $\dfrac{\partial f}{\partial x^a}=\partial_a f$ and makes up the components of $\nabla f$.  
