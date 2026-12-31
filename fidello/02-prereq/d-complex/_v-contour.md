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
As $C$ is a closed curve defined by a finite collection of smooth arcs, the total integral over it is denoted as $\oint_C$ and we call this a contour integral \cite{churchill_complex_1960}{97}{spiegel_schaum_2009a}{83}. Hence:
\begin{align*}
\oint_C f(z) dz &= \int_{B}^A f(z) dz + \int_A^B f(z) dz \\
&= -\dfrac{2R^3}{3} + \dfrac{2R^3}{3} \\
&= 0.
\end{align*}
The fact we got zero for this integral may seem like a fluke, but it is actually the norm when evaluating contour integrals of functions that are analytical within the region bound by our contour and on the contour itself \cite{spiegel_schaum_2009a}{115}.

## Integral theorems
Cauchy's theorem, also known as the Cauchy-Goursat theorem, states that:
\begin{align}
\oint_C f(z) dz &= 0 \label{ointC}
\end{align}
if $f(z)$ is analytical on $C$ and in the region bound by $C$ \cite{spiegel_schaum_2009a}{115}. Morera's theorem is the converse of this. It states that for some region $\mathcal{R}$, if Equation \eqref{ointC} is satisfied for all curves $C$ within the region, and $f(z)$ is continuous within this region, then $f(z)$ is analytical within the region \cite{spiegel_schaum_2009a}{145}.

Cauchy's integral formula states that:
\begin{align}
f^{(n)}(a) &= \dfrac{n!}{2\pi i} \oint_C \dfrac{f(z)}{(z-a)^{n+1}} dz,\hspace{2cm} n\in \{0, 1, 2, ...\} \label{cauchyintform}
\end{align}
\cite{spiegel_schaum_2009a}{144}.

Cauchy's inequality states that if $f(z)$ is analytical inside and on a circle centred at $z=a$ of radius $r$. Then:
\begin{align*}
|f^{(n)}(a)| \leq \dfrac{M\cdot n!}{r^n},\hspace{2cm}n\in \{0, 1, 2, ...\}.
\end{align*}
Where $M$ is the upper bound of $f(z)$'s absolute value on $C$ \cite{spiegel_schaum_2009a}{145}. 

If $f(z)$ has $k$ poles within the region bound by $C$, but is otherwise analytic within $C$ and on it, then:
\begin{align}
\oint_C f(z) dz = 2\pi i \sum_{j=1}^{k} b_j
\end{align}

Where $b_j$ is the residue of the $j$th pole. If $z_j$ denotes the $j$th pole's $z$ coordinate and $n_j$ denotes the order of the pole:
\begin{align}
b_j &= \lim_{z\rightarrow z_j} \dfrac{1}{(n_j-1)!} \dfrac{d^{n_j-1}}{dz^{n_j-1}} \left[(z-z_j)^{n_j} f(z)\right]
\end{align}
\cite{spiegel_schaum_2009a}{206}.

## Evaluate the integral $\displaystyle \oint_C \dfrac{e^{zt}}{z^2 (z^2+2z+2)} dz$ on the circle $|z|=3$.
This example is taken from \citet{spiegel_schaum_2009a}{213}, but the working is my own. One pole that will be within $|z|=3$ is $z=0$. Next we need to find the zeros of $z^2+2z+2$ and see if any lie within $|z|=3$. 
\begin{align*}
z^2+2z+2 &= 0 \\
z^2 + 2z + 1 + 1 &= 0 \\
(z+1)^2 + 1 &= 0 \\
(z+1)^2 &= - 1 \\
z+1 &= \pm \sqrt{-1} \\
&= \pm i \\
z &= -1 \pm i.
\end{align*}
The magnitude of this $z$ is $|-1 \pm i| = \sqrt{(-1)^2 + (\pm 1)^2} = \sqrt{1+1} = \sqrt{2}$. Since $\sqrt{2}$ is less than $3$, both of these poles lie within the circle $|z|=3$. Hence our integrand has two poles. Calculating the residue for $z=0$:
\begin{align*}
b_1 &= \lim_{z\rightarrow 0} \dfrac{1}{1!} \dfrac{d}{dz} \left(z^2 \cdot \dfrac{e^{zt}}{z^2 (z^2+2z+2)}\right) \\
&= \lim_{z\rightarrow 0} \dfrac{d}{dz} \left(\dfrac{e^{zt}}{z^2+2z+2}\right) \\
&= \lim_{z\rightarrow 0} \dfrac{t e^{zt}(z^2+2z+2) - e^{zt}(2z+2)}{(z^2+2z+2)^2} \\
&= \dfrac{t e^{0}(0+0+2) - e^{0}(0+2)}{(0+0+2)^2} \\
&= \dfrac{2t - 2}{4} \\
&= \dfrac{t-1}{2}. 
\end{align*}
As for the residue at $z=-1 \pm i$:
\begin{align*}
b_{2,3} &= \lim_{z\rightarrow -1 \pm i} (z-(-1\pm i)) \cdot \dfrac{e^{zt}}{z^2 (z^2+2z+2)} \\
&= \lim_{z\rightarrow -1 \pm i} \dfrac{e^{zt}}{z^2 (z-(-1\mp i))} \\
&= \dfrac{e^{(-1\pm i)t}}{(-1\pm i)^2 (\pm 2i)} \\
&= \dfrac{e^{(-1\pm i)t}}{(1\mp 2i -1) (\pm 2i)} \\
&= \dfrac{e^{(-1\pm i)t}}{(\mp 2i) (\pm 2i)} \\
&= \dfrac{e^{(-1\pm i)t}}{-4i^2} \\
&= \dfrac{e^{(-1\pm i)t}}{4}.
\end{align*}
Hence the total residue is:
\begin{align*}
\sum_j b_j &= \dfrac{t-1}{2} + \dfrac{e^{(-1+i)t}}{4} + \dfrac{e^{(-1-i)t}}{4} \\
&= \dfrac{t-1}{2} + \dfrac{e^{-t}}{4} (e^{it} + e^{-it}) \\
&= \dfrac{t-1}{2} + \dfrac{e^{-t}}{2} \cos{t}.
\end{align*}
Hence our integral is:
\begin{align*}
\oint_C \dfrac{e^{zt}}{z^2 (z^2+2z+2)} dz &= 2\pi i \sum_j b_j \\
&= \pi i \left(t-1 + e^{-t}\cos{t}\right).
\end{align*}

## Evaluate the integral $\displaystyle \int_{-\infty}^{\infty} \dfrac{x^2 dx}{(x^2+1)^2(x^2+2x+2)}$.
This question is taken from \citet{spiegel_schaum_2009a}{215}, but the working is my own. How can we evaluate a real integral like this using contour integration? Well, we consider a contour that will include our integral as part of it, such as the one in Figure \figref{contour} if $R\rightarrow \infty$. Our contour integral is therefore $\displaystyle \oint_C \dfrac{z^2 dz}{(z^2+1)^2(z^2+2z+2)}$. Two poles exist within this curve, namely one of order 2 at $z=i$ and another of degree 1 at $z=-1+i$. Evaluating the residue at $z=i$ yields:
\begin{align*}
b_1 &= \lim_{z\rightarrow i} \dfrac{1}{1!} \dfrac{d}{dz} \left((z-i)^2 \cdot \dfrac{z^2}{(z^2+1)^2(z^2+2z+2)}\right) \\
&= \lim_{z\rightarrow i} \dfrac{d}{dz} \left(\dfrac{z^2}{(z+i)^2(z^2+2z+2)}\right) \\
&= \lim_{z\rightarrow i} \dfrac{2z((z+i)^2(z^2+2z+2)) - z^2 \dfrac{d}{dz}[(z+i)^2(z^2+2z+2)]}{((z+i)^2(z^2+2z+2))^2} \\
&= \lim_{z\rightarrow i}\dfrac{2z((z+i)^2(z^2+2z+2)) - z^2 (2(z+i)(z^2+2z+2)+(2z+2)(z+i)^2)}{((z+i)^2(z^2+2z+2))^2} \\
&= \dfrac{2i((2i)^2(i^2+2i+2)) - i^2 (2(2i)(i^2+2i+2)+(2i+2)(2i)^2)}{((2i)^2(i^2+2i+2))^2} \\
&= \dfrac{-8i(2i+1) + (2(2i)(2i+1)-4(2i+2))}{(-4(2i+1))^2} \\
&= \dfrac{16 - 8i - 8 + 4i - 8i  - 8}{16(-4+1 + 4i)} \\
&= \dfrac{-12i}{16(-3+4i)} \\
&= \dfrac{-3i}{4(-3+4i)} \\
&= \dfrac{-3i(-3-4i)}{4(-3+4i)(-3-4i)} \\
&= \dfrac{9i - 12}{100}.
\end{align*}
As for the residue at $z=-1+i$:
\begin{align*}
b_2 &= \lim_{z\rightarrow -1 + i} (z-(-1+i)) \cdot \dfrac{z^2}{(z^2+1)^2(z^2+2z+2)} \\
&= \lim_{z\rightarrow -1 + i} \dfrac{z^2}{(z^2+1)^2(z-(-1-i))} \\
&= \dfrac{(-1+i)^2}{((-1+i)^2+1)^2(-1+i-(1-i))} \\
&= \dfrac{(-1)^2+i^2-2i}{((-1)^2+i^2-2i+1)^2(-1+i+1+i)} \\
&= \dfrac{-2i}{(-2i+1)^2(2i)} \\
&= \dfrac{-1}{((-2i)^2+1^2+2(-2i)(1))} \\
&= \dfrac{-1}{-4 + 1 - 4i} \\
&= \dfrac{-1}{-3-4i} \\
&= \dfrac{1}{3+4i} \\
&= \dfrac{3-4i}{25}.
\end{align*}
Hence the total residue is:
\begin{align*}
\sum_j b_j &= \dfrac{9i - 12}{100} + \dfrac{3-4i}{25} \\
&= \dfrac{9i - 12 + 12 - 16i}{100} \\
&= \dfrac{-7i}{100}.
\end{align*}
Hence our contour integral evaluates to:
\begin{align*}
\oint_C \dfrac{z^2 dz}{(z^2+1)^2(z^2+2z+2)} &= 2\pi i \sum_j b_j \\
&= 2\pi i \cdot \dfrac{-7i}{100} \\
&= \dfrac{7\pi}{50}.
\end{align*}
This should equal the integral over the semicircle part of the curve plus the integral over the $x$ axis part of the curve. For the semicircle we will use polar coordinates with $z=Re^{i\theta}$ for $\theta \in [0, \pi]$. Keep in mind we are also taking the limit as $R$ approaches infinity, too.

\begin{align*}
\lim_{R\rightarrow \infty} \int_{0}^{\pi} \dfrac{R^2e^{2i\theta} R i e^{i\theta} d\theta}{(R^2e^{2i\theta}+1)^2(R^2e^{2i\theta}+2Re^{i\theta}+2)} &= \lim_{R\rightarrow \infty} \int_{0}^{\pi} \dfrac{iR^3e^{3i\theta} d\theta}{(R^2e^{2i\theta}+1)^2(R^2e^{2i\theta}+2Re^{i\theta}+2)}.
\end{align*}
Notice how we have a third power of $R$ in the numerator and our maximum $R$ power in the denominator is six. Hence our denominator will got infinity far faster than our numerator and in the limit our integral will go to zero. Alternatively, we could use L'Hôpital's rule to derive this. You are welcome to do this calculation yourself if you want to try practising L'Hôpital's rule. As for the $x$ axis part of our integral, it is:
\begin{align*}
\lim_{R\rightarrow \infty} \int_{-R}^R \dfrac{x^2 dx}{(x^2+1)^2(x^2+2x+2)} &= \int_{-\infty}^{\infty} \dfrac{x^2 dx}{(x^2+1)^2(x^2+2x+2)}.
\end{align*}
Hence we can write our contour integral as:
\begin{align*}
\oint_C \dfrac{z^2 dz}{(z^2+1)^2(z^2+2z+2)} &= \lim_{R\rightarrow \infty} \int_{0}^{\pi} \dfrac{iR^3e^{3i\theta} d\theta}{(R^2e^{2i\theta}+1)^2(R^2e^{2i\theta}+2Re^{i\theta}+2)} + \int_{-R}^R \dfrac{x^2 dx}{(x^2+1)^2(x^2+2x+2)} \\
&= 0 + \int_{-\infty}^{\infty} \dfrac{x^2 dx}{(x^2+1)^2(x^2+2x+2)} \\
&= \int_{-\infty}^{\infty} \dfrac{x^2 dx}{(x^2+1)^2(x^2+2x+2)}.
\end{align*}
As we now our contour integral equals $\dfrac{7\pi}{50}$:
\begin{align*}
\int_{-\infty}^{\infty} \dfrac{x^2 dx}{(x^2+1)^2(x^2+2x+2)} &= \dfrac{7\pi}{50}.
\end{align*}