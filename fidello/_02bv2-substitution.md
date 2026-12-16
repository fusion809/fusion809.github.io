#### Integration by substitution
The integral equivalent to Equation \eqref{chaindiff} is called integration by substitution. In it, we attempt to change our variable of integration. Say, for instance, that we have the integral:
\begin{align*}
\int e^{\cos{x}} \sin{x} dx.
\end{align*}
We would use $u=\cos{x}$ as our new variable. Then $du=\dfrac{du}{dx}dx$. $\dfrac{du}{dx}=-\sin{x}$. Hence $du=-\sin{x}dx$ and $\sin{x}dx=-du$. Hence our integral becomes:
\begin{align*}
\int e^{\cos{x}} \sin{x} dx &= \int e^u \cdot -du \\
&= -\int e^u du \\
&= -e^u + C \\
&= -e^{\cos{x}} + C.
\end{align*}
