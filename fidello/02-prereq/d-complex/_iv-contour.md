# Complex integration
\figure{contour}{right}{700px}{/assets/Infinite%20semicircle.svg}{An example of a curve we might calculate the contour integral of in complex analysis.}
Complex integration is when we evaluate line integrals in the complex plane. Typically we define our curves as oriented counterclockwise. That means we integrate over the parts of our curve in the counterclockwise direction. Say, for instance, we wanted to integrate over Figure \figref{contour} with the function $f(z)=z^2$, we would first evaluate the semicircle part of the curve from $B$ to $A$. To evaluate this part of the integral we will switch to polar coordinates with $z=Re^{i\theta}$ and hence $dz=iRe^{i\theta}d\theta$:
\begin{align*}
\int_{B}^A f(z) dz &= \int_{0}^{\pi} f(Re^{i\theta})  \cdot iRe^{i\theta}d\theta \\
&= \int_{0}^{\pi} (Re^{i\theta})^2  \cdot iRe^{i\theta}d\theta \\
&= \int_0^{\pi} iR^3e^{3i\theta} d\theta \\
&= iR^3 \int_0^{\pi} e^{3i\theta} d\theta \\
&= iR^3 \left[\dfrac{e^{3i\theta}}{3i}\right]_0^{\pi} \\
&= \dfrac{R^3}{3} \left[e^{3i\theta}\right]_0^{\pi} \\
&= \dfrac{R^3}{3} \left[e^{3\pi i}-e^{0}\right] \\
&= \dfrac{R^3}{3} (-1-1) \\
&= -\dfrac{2R^3}{3}. 
\end{align*}
The part of our integral that is on the positive $x$ axis, will need to be evaluated from $A=-R$ to $B=R$ and there $z=x$. Hence we get:
\begin{align*}
\int_A^B f(z) dz &= \int_{-R}^R f(x) dx \\
&= \int_{-R}^R x^2 dx \\
&= \left[\dfrac{x^3}{3}\right]_{-R}^R \\
&= \dfrac{R^3}{3} - \dfrac{(-R)^3}{3} \\
&= \dfrac{R^3}{3} - \left(-\dfrac{R^3}{3}\right) \\
&= \dfrac{2R^3}{3}.
\end{align*}
As $C$ is a closed curve defined by a finite collection of smooth arcs, the total integral over it is denoted as $\oint_C$ and we call this a contour integral \cite{churchill_complex_1960}{97}{spiegel_schaum_2009}{83}. Hence:
\begin{align*}
\oint_C f(z) dz &= \int_{B}^A f(z) dz + \int_A^B f(z) dz \\
&= -\dfrac{2R^3}{3} + \dfrac{2R^3}{3} \\
&= 0.
\end{align*}
The fact we got zero for this integral may seem like a fluke, but it is actually the norm when evaluating contour integrals of functions that are analytical within the region bound by our contour. There is even a theorem about it called Cauchy's theorem \cite{spiegel_schaum_2009}{115}.