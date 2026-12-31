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
The fact we got zero for this integral may seem like a fluke, but it is actually the norm when evaluating contour integrals of functions that are analytical within the region bound by our contour and on the contour itself \cite{spiegel_schaum_2009}{115}.

## Integral theorems
Cauchy's theorem, also known as the Cauchy-Goursat theorem, states that:
\begin{align}
\oint_C f(z) dz &= 0 \label{ointC}
\end{align}
if $f(z)$ is analytical on $C$ and in the region bound by $C$ \cite{spiegel_schaum_2009}{115}. Morera's theorem is the converse of this. It states that for some region $\mathcal{R}$, if Equation \eqref{ointC} is satisfied for all curves $C$ within the region, and $f(z)$ is continuous within this region, then $f(z)$ is analytical within the region \cite{spiegel_schaum_2009}{145}.

Cauchy's integral formula states that:
\begin{align}
f^{(n)}(a) &= \dfrac{n!}{2\pi i} \oint_C \dfrac{f(z)}{(z-a)^{n+1}} dz,\hspace{2cm} n\in \{0, 1, 2, ...\} \label{cauchyintform}
\end{align}
\cite{spiegel_schaum_2009}{144}.

Cauchy's inequality states that if $f(z)$ is analytical inside and on a circle centred at $z=a$ of radius $r$. Then:
\begin{align*}
|f^{(n)}(a)| \leq \dfrac{M\cdot n!}{r^n},\hspace{2cm}n\in \{0, 1, 2, ...\}.
\end{align*}
Where $M$ is the upper bound of $f(z)$'s absolute value on $C$ \cite{spiegel_schaum_2009}{145}. 

If $f(z)$ has $k$ poles within the region bound by $C$, but is otherwise analytic within $C$ and on it, then:
\begin{align}
\oint_C f(z) dz = 2\pi i \sum_{j=1}^{k} b_j
\end{align}

Where $b_j$ is the residue of the $j$th pole. If $z_j$ denotes the $j$th pole's $z$ coordinate and $n_j$ denotes the order of the pole:
\begin{align}
b_j &= \lim_{z\rightarrow z_j} \dfrac{1}{(n_j-1)!} \dfrac{d^{n_j-1}}{dz^{n_j-1}} \left[(z-z_j)^{n_j} f(z)\right]
\end{align}
\cite{spiegel_schaum_2009}{206}.