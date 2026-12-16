### Integrating factor method
Say we have a differential equation of the form:
\begin{align}
y'(x) + P(x)y(x) &= Q(x). \label{IntDE}
\end{align}
Then we can use the integrating factor method, where:
\begin{align*}
I(x) &= e^{\int P(x) dx}.
\end{align*}
Say we multiply Equation \eqref{IntDE} by $I(x)$:
\begin{align*}
I(x)y'(x) + I(x)P(x)y(x) &= I(x)Q(x). \label{IntIDE}
\end{align*}
Keeping in mind that $I'(x)=P(x)I(x)$. Then, using product rule of differentiation:
\begin{align*}
\dfrac{d}{dx}(I(x)y(x)) &= I(x)y'(x) + I'(x)y(x) \\
&= I(x) y'(x) + I(x)P(x) y(x).
\end{align*}
Hence Equation \eqref{IntIDE} can be rewritten as:
\begin{align*}
\dfrac{d}{dx}(I(x)y(x)) &= I(x)Q(x).
\end{align*}
Integrating both sides yields:
\begin{align*}
I(x)y(x) &= \int I(x) Q(x) dx \\
y(x) &= \dfrac{1}{I(x)} \int I(x) Q(x) dx.
\end{align*}
We can also combine this technique with the rearranging and integrating technique previously covered. 