# Laurent series
\figure{Annulus}{right}{600px}{/fidello/svg/Annulus.svg}{R is the annulus of convergence for our Laurent series.}
There is an extension of Taylor series to the complex plane called the Laurent series \cite{spiegel_schaum_2009a}{174}. In it, if $f(z)$ is analytic on the circles $C_1$ and $C_2$ and in the annulus region $R$, we can write:
\begin{align}
f(z) &= \sum_{n=-\infty}^{\infty} a_n (z-z_0)^n, \hspace{2cm} \forall R_1 < |z-z_0| < R_2
\end{align}
where:
\begin{align}
a_n &= \dfrac{1}{2\pi i} \oint_{C_1} \dfrac{f(z)}{(z-z_0)^{n+1}} dz.
\end{align}
$z_0$ is analogous to the $a$ in our Taylor series as it is arbitrary. Equation \eqref{cauchyintform} helps us see how the Laurent series is connected to the Taylor series as for non-negative $n$, $a_n = \dfrac{f^{(n)}(z_0)}{n!}$. As for negative $n$, $a_n=0$ if $f(z)$ is analytic in the region bound by $C_1$ as well as on $C_1$. 

## Example: find the Laurent series of $f(z)=\dfrac{e^{2z}}{(z-1)^3}$
This example comes from \citet{spiegel_schaum_2009a}{188}. Hence $z_0=1$ will be most suitable. As for $R_1$ it should be infinite and $R_2$ can be arbitrarily small. 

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
\dfrac{e^{2z}}{(z-1)^3} &= \sum_{n=-3}^{\infty} \dfrac{2^{n+3} e^{2}}{(n+4)!} (z-1)^{n}, \hspace{2cm}|z-1| > 0.
\end{align*}

## Example: find the Laurent series for $f(z)=\dfrac{e^{z}}{(z-1)(z+2)}$ at $z_0=1$. 
The inner circle of our annulus will be arbitrarily small but the outer circle will be of radius <3, as this is how far we need to go to reach the $z=-2$ pole. Hence, for $n\geq -1$:
\begin{align*}
a_n &= \dfrac{1}{2\pi i}\oint_C \dfrac{\cos{z}}{(z-1)^{n+2}(z+2)} dz \\
&= \dfrac{1}{2\pi i} \cdot 2\pi i \lim_{z\rightarrow 1} \dfrac{1}{(n+2)!} \dfrac{d^{n+1}}{dz^{n+1}} \left[(z-1)^{n+2} \cdot \dfrac{e^{z}}{(z-1)^{n+2}(z+2)}\right] \\
&= \lim_{z\rightarrow 1} \dfrac{1}{(n+2)!} \dfrac{d^{n+1}}{dz^{n+1}} \left[\dfrac{e^{z}}{(z+2)}\right] \\
&= \lim_{z\rightarrow 1} \dfrac{1}{(n+2)!} \dfrac{d^{n+1}}{dz^{n+1}} e^{z}(z+2)^{-1}.
\end{align*}
The product rule can be generalized to the $n+1$th derivative:
\begin{align*}
\dfrac{d^{n+1}}{dz^{n+1}} (uv) &= \sum_{k=0}^{n+1} \binom{n+1}{k} u^{(n+1-k)} v^{(k)}.
\end{align*}
Hence we get:
\begin{align*}
\lim_{z\rightarrow 1} \dfrac{1}{(n+2)!} \dfrac{d^{n+1}}{dz^{n+1}} e^{z}(z+2)^{-1} &= \lim_{z\rightarrow 1} \dfrac{1}{(n+2)!} \sum_{k=0}^{n+1} \binom{n+1}{k} e^{z} (-1)^{k} k! (z+2)^{-(k+1)} \\
&= \dfrac{1}{(n+2)!} \sum_{k=0}^{n+1} \binom{n+1}{k} e (-1)^{k} k! 3^{-(k+1)} \\
&= \dfrac{e}{(n+2)!} \sum_{k=0}^{n+1} (-1)^{k} \dfrac{(n+1)!}{(n+1-k)!} 3^{-(k+1)} \\
&= \dfrac{e}{n+2} \sum_{k=0}^{n+1} \dfrac{(-1)^k}{3^{k+1}(n+1-k)!}.
\end{align*}
Hence:
\begin{align*}
\dfrac{e^z}{(z-1)(z+2)} &= \sum_{n=-1}^{\infty} \dfrac{e(z-1)^n}{n+2} \sum_{k=0}^{n+1} \dfrac{(-1)^k}{3^{k+1}(n+1-k)!}, \hspace{2cm}\forall |z-1|<3. 
\end{align*}