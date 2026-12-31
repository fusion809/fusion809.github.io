# Laurent series
There is an extension of Taylor series to the complex plane called the Laurent series \cite{spiegel_schaum_2009}{174}. In it, we write:
\begin{align}
f(z) &= \sum_{n=-\infty}^{\infty} a_n (z-z_0)^n
\end{align}
where:
\begin{align}
a_n &= \dfrac{1}{2\pi i} \oint_C \dfrac{f(z)}{(z-z_0)^{n+1}} dz.
\end{align}
This is a contour integral over a curve $C$ that includes the point $z=z_0$. $z_0$ is analogous to the $a$ in our Taylor series as it is arbitrary. Equation \eqref{cauchyintform} helps us see how the Laurent series is connected to the Taylor series as for non-negative $n$, $a_n = \dfrac{f^{(n)}(z_0)}{n!}$. As for negative $n$, $a_n=0$ if $f(z)$ is analytic in $C$. 