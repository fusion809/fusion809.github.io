# Complex derivatives
In order for $f(z)$ to be differentiable, it must satisfy the Cauchy-Riemann equations. Let $f(z)=u(x,y)+iv(x,y)$, then the Cauchy-Riemann equations are:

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
Hence the Cauchy-Riemann equations are not, in general, satisfied and $f(z)$ is not differentiable. At the origin, the equations are satisfied due to $x=y=0$ at this point and hence at this point, the function is differentiable. 

## Gradient
The gradient of a function $f(z)$ is defined in the complex plane as:
\begin{align*}
\nabla f &= \dfrac{\partial f}{\partial x} + i\dfrac{\partial f}{\partial y} \\
&= 2\dfrac{df}{dz^{*}}
\end{align*}
\cite{spiegel_schaum_2009a}{84}. Alternatively:
\begin{align*}
\nabla^{*} f &= \dfrac{\partial f}{\partial x} - i\dfrac{\partial f}{\partial y} \\
&= 2\dfrac{df}{dz}
\end{align*}
\cite{spiegel_schaum_2009a}{84}.