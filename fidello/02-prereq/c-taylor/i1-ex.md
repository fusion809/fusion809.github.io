#### $e^x$
Say, for instance, we calculate the Maclaurin series for $e^x$. Why $e^x$? Because the $n$th derivative of $e^x$ is just $e^x$, and evaluating this at $x=0$ yields 1. Hence:

\begin{align}
e^x &= \sum_{n=0}^{\infty} \dfrac{x^n}{n!} \label{ex}
\end{align}
is the Maclaurin series of $e^x$. Returning to our previous discussion on order approximations, the first-order approximation to $e^x$ based on this Maclaurin series would be the Maclaurin series terms up until $n=1$. Which for $e^x$ would be $1+x$. Likewise, a second-order approximation of $e^x$ would be $1+x+\dfrac{x^2}{2}$. The higher order the approximation, the closer it is likely to be to the true value of our function. 