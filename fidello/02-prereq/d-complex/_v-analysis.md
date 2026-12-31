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

## Example: find the Laurent series of $f(z)=\dfrac{e^{2z}}{(z-1)^3}$
Hence $z_0=1$ will be most suitable. 

\begin{align*}
a_n &= \dfrac{1}{2\pi i} \oint_C \dfrac{e^{2z}}{(z-1)^3(z-1)^{n+1}} dz \\
&= \dfrac{1}{2\pi i} \oint_C \dfrac{e^{2z}}{(z-1)^{n+4}} dz \\
\end{align*}

If $n \leq -4$, our pole will be removed and our integrand will be analytic throughout the complex plane. Hence $a_n$ will be zero by the Cauchy theorem. 

\begin{align*}
a_{-3} &= \dfrac{1}{2\pi i} \oint_C \dfrac{e^{2z}}{(z-1)^{1}} dz \\
&= \lim_{z\rightarrow 1} (z-1) \cdot \dfrac{e^{2z}}{(z-1)} \\
&= e^{2} \\
a_n &= \dfrac{1}{2\pi i} \oint_C \dfrac{e^{2z}}{(z-1)^{n+4}} dz \\
&= \dfrac{1}{2\pi i} \cdot 2\pi i b_1 \\
&= b_1 \\
&= \lim_{z\rightarrow 1} \dfrac{1}{(n+4)!} \dfrac{d^{n+3}}{dz^{n+3}} \left[(z-1)^{n+4} \cdot \dfrac{e^{2z}}{(z-1)^{n+4}}\right] \\
&= \lim_{z\rightarrow 1} \dfrac{1}{(n+4)!} \dfrac{d^{n+3}}{dz^{n+3}} \left[e^{2z}\right] \\
&= \lim_{z\rightarrow 1} \dfrac{1}{(n+4)!} 2^{n+3} e^{2z} \\
&= \dfrac{2^{n+3} e^{2}}{(n+4)!}.
\end{align*}
Hence our Laurent series is:
\begin{align*}
\dfrac{e^{2z}}{(z-1)^3} &= \sum_{n=-3}^{\infty} \dfrac{2^{n+3} e^{2}}{(n+4)!} (z-1)^{n}.
\end{align*}