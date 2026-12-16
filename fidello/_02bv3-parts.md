#### Integration by parts
Integration by parts is essentially the integral counterpart to the product rule of differentiation (Equation \eqref{proddiff}). In it, we apply the formula:
\begin{align*}
\int u v' dx &= uv - \int u'vdx.
\end{align*}
Which can be more succinctly written as:
\begin{align*}
\int udv &= uv - \int v du.
\end{align*}
For instance, if we are integrating:
\begin{align*}
\int x \ln{x} dx
\end{align*}
we can call $u=x$ and $v'=\ln{x}$. Hence $u'=1$ and $v=x\ln{x}-x$. Hence:
\begin{align*}
\int x\ln{x} dx &= uv - \int u' v dx \\
&= x(x\ln{x}-x) - \int 1\cdot (x\ln{x}-x) dx\\
&= x^2 \ln{x} - x^2 - \left(\int x\ln{x}dx - \int xdx\right)\\
&= x^2 \ln{x} - x^2 - \int x\ln{x}dx + \frac{1}{2}x^2\\
&= x^2 \ln{x} - \frac{1}{2}x^2 - \int x\ln{x}dx.
\end{align*}
Adding $\displaystyle \int x \ln{x} dx$ to both sides yields:
\begin{align*}
2\int x\ln{x} dx &= x^2 \ln{x} - \dfrac{x^2}{2} + C\\
\int x\ln{x} dx &= \dfrac{x^2 \ln{x}}{2} - \dfrac{x^2}{4} + C.
\end{align*}