@def hassim=false;
@def title="Multiple integrals — Prerequisite mathematics — Fidello"
@def mintoclevel=1

We have explored a little how differentiation is adapted to multivariable functions, I guess it is only fitting we also cover how integration changes. With a one-dimensional function, we can integrate with respect to a single variable, whereeas with a function with multiple different variables as inputs we can integrate with respect to each of these variables. 

We can also integrate with respect to volume in three-dimensional space, or surface area. Integrating with respect to volume when we are in Cartesian coordinates is equivalent to integrating on $x$, $y$ and $z$. We can also integrate with respect to area in two-dimensional space. Again, in Cartesian coordinates this would be the equivalent ot just integrating with respect to two of three of our Cartesian coordinates, such as $x$ and $y$. 

Say, for instance, we wished to integrate $x^2y \cos{z}$ with respect to $x$, $y$ and $z$ with the bounds $0 \leq x \leq 3$ and $0 \leq y \leq 2$ and $0 \leq z \leq 2\pi$. Then we would write this as:
\begin{align*}
\int_0^{2\pi} \int_0^2 \int_0^3 x^2 y \cos{z} dx dy dz &= \int_0^{2\pi} \int_0^2 \left[ \frac{x^3 y}{3} \cos{z} \right]_0^3 dy dz \\
&= \int_0^{2\pi} \int_0^2 \frac{27y}{3} \cos{z} dy dz \\
&= \int_0^{2\pi} \int_0^2 9y \cos{z} dy dz \\
&= \int_0^{2\pi} \left[ \frac{9y^2}{2} \cos{z} \right]_0^2 dz \\
&= \int_0^{2\pi} \frac{9(4)}{2} \cos{z} dz \\
&= \int_0^{2\pi} 18 \cos{z} dz \\
&= \left[ 18 \sin{z} \right]_0^{2\pi} \\
&= 0.
\end{align*}
Note how whenever we integrate with respect to a variable, we treat the other variables like they are constants. 

# Gaussian integral
To demonstrate the power of double integrals, we will evaluate the Gaussian integral $\int_{-\infty}^{\infty} e^{-x^2}dx$ using double integration. This integral comes up when we are dealing with the normal distribution and there is no exact antiderivative for this funciton in terms of standard functions. Technically, there is a function called the error function tha is defined as the antiderivative for this very integral, but it is more of a definition than a solution in terms of basic functions.

If we define $I=\int_{-\infty}^{\infty} e^{-x^2} dx$, then:
\begin{align*}
I &= \int_{-\infty}^{\infty} e^{-y^2} dy \\
I^2 &= \int_{-\infty}^{\infty} e^{-x^2} dx \int_{-\infty}^{\infty} e^{-y^2} dy \\
&= \int_{-\infty}^{\infty} \int_{-\infty}^{\infty} e^{-x^2} e^{-y^2} dx dy \\
&= \int_{-\infty}^{\infty} \int_{-\infty}^{\infty} e^{-(x^2+y^2)} dx dy.
\end{align*}
Changing to polar coordinates, $x^2+y^2=r^2$ and:
\begin{align*}
dxdy &= \det{\mathbf{J}} drd\theta
\end{align*}
Where $\mathbf{J}$ is the Jacobian for transforming from Cartesian coordinates to polar coordinates. So it is:
\begin{align*}
\begin{bmatrix}
\dfrac{\partial x}{\partial r} & \dfrac{\partial x}{\partial \theta} \\
\dfrac{\partial y}{\partial r} & \dfrac{\partial y}{\partial \theta}
\end{bmatrix} &= \begin{bmatrix}
\cos{\theta} & -r\sin{\theta} \\
\sin{\theta} & r\cos{\theta}
\end{bmatrix}.
\end{align*}
Hence its determinant is:
\begin{align*}
\det{\mathbf{J}} &= \cos{\theta}(r\cos{\theta}) - (-r\sin{\theta})\sin{\theta} \\
&= r\cos^2{\theta} + r\sin^2{\theta} \\
&= r(\cos^2{\theta} + \sin^2{\theta}) \\
&= r.
\end{align*}
Hence $dxdy$ is:
\begin{align*}
dxdy &= rdrd\theta.
\end{align*} 
Our bounds go from $-\infty < x < \infty$ to $-\infty < y < \infty$ to $0 \leq r < \infty$ and $0 \leq \theta \leq 2\pi$.

\begin{align*}
I^2 &= \int_0^{2\pi} \int_0^\infty e^{-r^2} rdrd\theta
\end{align*}
Let $u=r^2$, then $du=2rdr$. Hence $re^{-r^2}dr=\dfrac{1}{2} e^{-u} du$. The bounds will be $0 \leq u < \infty$:
\begin{align*}
I^2 &= \int_0^{2\pi} \left[ -\frac{e^{-u}}{2} \right]_0^\infty d\theta \\
&= \int_0^{2\pi} \frac{1}{2} d\theta \\
&= \left[ \frac{\theta}{2} \right]_0^{2\pi} \\
&= \pi.
\end{align*}
Since $I^2=\pi$, we have $I=\sqrt{\pi}$. We disregarding the negative possibility since the function $e^{-x^2}$ is always positive.

---

← [Fourier series](/fidello/02-prereq/l-fourier/) | [Prerequisite mathematics](/fidello/02-prereq/) | [Differential equations](/fidello/03-de/) →
