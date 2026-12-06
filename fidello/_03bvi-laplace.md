### Laplace transform
The Laplace transform provides a method for converting linear ordinary differential equations into algebraic equations. It is defined as:
\begin{align*}
\mathcal{L}(f) &= \int_0^{\infty} f(t) e^{-st} dt.
\end{align*}
Where $s$ is a complex number. It is invertible, although the inverse Laplace transform requires some knowledge of complex analysis to define, so I am going to skip the definition. The Lapace transform of derivatives is also well-known:
\begin{align*}
\mathcal{L}(f^{(n)}) &= s^n \mathcal{L}(f) - \sum_{k=1}^{n} s^{n-k} f^{(k-1)}(0).
\end{align*}