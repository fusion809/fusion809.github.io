### Limits
Limits provide us a way to define a function's value at a point where the function may not be defined. Say we have the function $f(x)=\dfrac{\sin{x}}{x}$ and we wanted to know what $f(0)$ is. Substiting $x=0$ into $f(x)$ would give $\dfrac{0}{0}$, which is undefined. Limits provide us a way of getting around this issue. To define $f(0)$ we could find $\lim_{x\rightarrow 0} \dfrac{\sin{x}}{x}$. This is read as "the limit of sine x over x as x approaches 0". An interesting quality of $\sin{x}$ is that when $x$ is close to $0$, $\sin{x}$ is well approximated by $x$. Hence we could rewrite our limit as:
\begin{align*}
\lim_{x\rightarrow 0} \dfrac{\sin{x}}{x} &= \lim_{x\rightarrow 0}\dfrac{x}{x} \\
&= \lim_{x\rightarrow 0} 1.
\end{align*}
Now our limiting function no longer depends on $x$, so our limit is just going to be 1. Hence $f(0)=1$, if we define it through this limit.