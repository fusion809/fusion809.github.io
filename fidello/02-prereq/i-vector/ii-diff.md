### Differentiation
We can also construct vectors using scalar functions and a vector operator known as the gradient operator. It is denoted as $\nabla$ and it is defined as \cite{spiegel_schaum_2009}{69}:
\begin{align*}
\nabla &= \left(\dfrac{\partial}{\partial x}, \dfrac{\partial}{\partial y}, \dfrac{\partial}{\partial z}\right).
\end{align*}
If we apply this operator to a function, say $f(x,y,z)$ we get:
\begin{align*}
\nabla f &= \left(\dfrac{\partial f}{\partial x}, \dfrac{\partial f}{\partial y}, \dfrac{\partial f}{\partial z}\right).
\end{align*}
This is a vector in the direction that $f$ increases most rapidly. The magnitude of this vector is the rate of change of $f$ in that direction. It is called the gradient of $f$.

If we have a vector $\mathbf{v}$, we can calculate its divergence and curl and denote it using $\nabla$. Specifically the divergence is \cite{spiegel_schaum_2009}{70}:
\begin{align*}
\nabla \cdot \mathbf{v} &= \dfrac{\partial v_1}{\partial x} + \dfrac{\partial v_2}{\partial y} + \dfrac{\partial v_3}{\partial z}.
\end{align*}
As its name suggests, it is a measure of how much the vector field is diverging or converging at each point.

Its curl is defined as \cite{spiegel_schaum_2009}{71}:
\begin{align*}
\nabla \times \mathbf{v} &= \begin{vmatrix}
\hat{\mathbf{i}} & \hat{\mathbf{j}} & \hat{\mathbf{k}} \\
\frac{\partial}{\partial x} & \frac{\partial}{\partial y} & \frac{\partial}{\partial z} \\
v_1 & v_2 & v_3
\end{vmatrix}.
\end{align*}
As the name suggests the curl of a vector field is a measure of its rotational tendency.

$\Delta$ is an operator known as the Laplacian. It is defined as \cite{spiegel_schaum_2009}{72}:
\begin{align*}
\Delta &= \nabla \cdot \nabla\\
&= \left(\dfrac{\partial}{\partial x}, \dfrac{\partial}{\partial y}, \dfrac{\partial}{\partial z}\right) \cdot \left(\dfrac{\partial}{\partial x}, \dfrac{\partial}{\partial y}, \dfrac{\partial}{\partial z}\right) \\
&= \dfrac{\partial^2}{\partial x^2} + \dfrac{\partial^2}{\partial y^2} + \dfrac{\partial^2}{\partial z^2}.
\end{align*}
Directional derivatives give us the gradient of our function in a specified direction. We specify the direction using a unit vector (vector of length 1) $\hat{\mathbf{u}}$. Then the directional derivative in $\hat{\mathbf{u}}$'s direction is:
\begin{align*}
\nabla_{\hat{\mathbf{u}}} f &= \hat{\mathbf{u}} \cdot \nabla f.
\end{align*}