#### Example: find the turning point(s) of $x^4-20x^2+64$ and classify them
Differentiating $x^4-20x^2+64$ requires the application of the power rule and Equation \eqref{addrulediff}. Its derivative should be:
\begin{align*}
\dfrac{d}{dx} \left(x^4-20x^2+64\right) &= 4x^3 - 40x \\
&= 4x(x^2-10).
\end{align*}
Setting this to zero to find stationary points:
\begin{align*}
4x(x^2-10) &= 0.
\end{align*}
Applying the null factor law (if two things multiply to zero, at least one of them must be zero), we get:
\begin{align*}
4x &= 0 \\
x &= 0 \\
x^2 - 10 &= 0
x^2 &= 10 \\
x &= \pm sqrt{10}.
\end{align*}
Hence we have three stationary points: $x=-\sqrt{10}$, $x=0$ and $x=\sqrt{10}$. Next, we will find the second derivative and substitute these $x$ values into it to determine the nature of our stationary points. The second derivative is:
\begin{align*}
\dfrac{d^2}{dx^2} (x^4-20x^2+64) &= 12x^2 - 40.
\end{align*}
Notice how $x$ only appears in this expression as a square. If you square a negative number, you get the same result as squaring the corresponding positive number. Hence $x=-\sqrt{10}$ and $x=\sqrt{10}$ will give us the same second derivative. Substituting in $x=\pm \sqrt{10}$ yields:
\begin{align*}
\dfrac{d^2}{dx^2} (x^4-20x^2+64) \Big|_{x=\pm\sqrt{10}} &= 12 (\pm\sqrt{10})^2 - 40 \\
&= 12(10) - 40 \\
&= 80.
\end{align*}
As this is positive, these are minimums for $x^4-20x^2+64$. As for $x=0$, we get:
\begin{align*}
\dfrac{d^2}{dx^2} (x^4-20x^2+64) \Big|_{x=0} &= 12(0)^2-40 \\
&= - 40.
\end{align*}
Hence $x=0$ is a maximum of $x^4 - 20x^2 + 64$. Finally, we will determine the coordinates of these turning points. As our original function has only even powers of $x$ and even powers return the same result for both positive and negative inputs, $x=\sqrt{10}$ and $x=-\sqrt{10}$ will yield the same $y$ value. So let's substitute $x=\sqrt{10}$ into $x^4-20x^2+64$:
\begin{align*}
\left( \sqrt{10} \right)^4 - 20 \left( \sqrt{10} \right)^2 + 64 &= (10)^2 - 20(10) + 64 \\
&= 100 - 200 + 64 \\
&= -36.
\end{align*}
As for $x=0$, we get 64. Hence our three turning points are $(-\sqrt{10}, -36)$ (minimum), $(0, 64)$ (maximum) and $(\sqrt{10}, -36)$ (minimum). 