# Complex functions
To define functions in the complex plane, we define $z=x+iy$. In order for $f(z)$ to be differentiable, it must satisfy the Cauchy-Riemann equations. Let $f(z)=u(x,y)+iv(x,y)$, then the Cauchy-Riemann equations are:

\begin{align}
\frac{\partial u}{\partial x} = \frac{\partial v}{\partial y} \label{cauchy-riemann-1}\\
\frac{\partial u}{\partial y} = -\frac{\partial v}{\partial x} \label{cauchy-riemann-2}
\end{align}

\cite{churchill_complex_1960}{35}. If $f(z)$ is defined in terms of $z=x+iy$, then differentiating with respect to $x$ should yield the same result as differentiating with respect to $iy$. Hence:

\begin{align*}
\dfrac{\partial f}{\partial x} &= \dfrac{\partial u}{\partial x} + \dfrac{\partial v}{\partial x}i \\
\dfrac{\partial f}{\partial (iy)} &= i^{-1} \dfrac{\partial f}{\partial y} \\
&= -i \left(\dfrac{\partial u}{\partial y} + \dfrac{\partial v}{\partial y}i\right) \\
&= -\dfrac{\partial u}{\partial y}i + \dfrac{\partial v}{\partial y} \\
&= \dfrac{\partial v}{\partial y}-\dfrac{\partial u}{\partial y}i.
\end{align*}
Equating real and imaginary parts yields the Cauchy-Riemann equations. 

## Example: determine whether $f(z)=|z|^2$ is differentiable.

\begin{align*}
f(z) &= |z|^2 \\
&= zz^{*} \\
&= x^2 + y^2.
\end{align*}
Hence $u=x^2+y^2$ and $v=0$. Thus:

\begin{align*}
\dfrac{\partial u}{\partial x} &= 2x \\
\dfrac{\partial u}{\partial y} &= 2y \\
\dfrac{\partial v}{\partial x} &= 0 \\
\dfrac{\partial v}{\partial y} &= 0.
\end{align*}
Hence the Cauchy-Riemann equations are not, in general, satisfied and $f(z)$ is not differentiable. At the origin, the equations are satisfied due to $x=y=0$ at this point. 

## Analytical functions
A function is analytical at a point $z_0$ if its complex derivative is defined both at $z_0$ and at every point in the neighbourhood of $z_0$ \cite{churchill_complex_1960}{40}. A neighbourhood is defined as a disc $|z-z_0|\lt r$ where $r \in \mathbb{R}^+$ \cite{churchill_complex_1960}{16}. This inequality does not need to be satisfied for all possible values of $r$, just some. You can imagine $|z-z_0| \lt r$ as a circle centred at $z=z_0$. A function is analytical within a domain if its complex derivative is defined at every point in that domain \cite{churchill_complex_1960}{40}. 

The term **holomorphic** is often used as a synonym for analytical \cite{spiegel_schaum_2009}{77}.  Some authors do distinguish between the two terms, such as by saying that holomorphic refers to functions that are analytical on certain classes of domains \cite{churchill_complex_1960}{40}. **Antiholomorphic** can be used to refer to functions that are analytical with respect to $z^{*}$. That is, they are functions for which $\dfrac{df}{dz^{*}}$ is defined at $z_0$ and in a neighbour of points around $z_0$ or in a specified domain. 