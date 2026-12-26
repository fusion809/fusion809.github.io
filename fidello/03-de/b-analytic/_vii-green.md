# Green's function
Green's functions provides us a way to solve the inhomogeneous differential equation:
\begin{align}
\hat{L}u(x) &= f(x). \label{Luf}
\end{align}
Where $\hat{L}$ is a linear differential operator. For instance, for the inhomogeneous Airy equation it would be:
\begin{align*}
\hat{L} &= \dfrac{d^2}{dx^2}-x.
\end{align*}
and if $f(x)=x$, our differential equation would be:
\begin{align*}
\dfrac{d^2u}{dx^2}-xu &= x.
\end{align*}
If we denote the Green's function solution by $G(x, y)$, then Equation \eqref{Luf} becomes:
\begin{align}
\hat{L}G(x, y) &= \delta(x-y)
\end{align}
\cite{lancaster_quantum_2014}{145}.
In this event, the solution to Equation \eqref{Luf} is:
\begin{align*}
u(x) &= \int_{-\infty}^{\infty} G(x, y)f(y) dy.
\end{align*}
To solve our previous inhomogeneous Airy equation, for instance, we first solve the homogeneous part to get the linearly independent solutions $u_1(x)=\mathrm{Ai}(x)$ and $u_2(x)=\mathrm{Bi}(x)$. If we impose the boundary conditions:
\begin{align*}
u(0) &= 0 \\
\lim_{x\rightarrow \infty} u(x) &= 0.
\end{align*}
Next we must choose two separate solutions involving a linear combination of $u_1$ and $u_2$ that satisfy each of the boundary conditions. For instance, to satisfy the left boundary condition of $u(0)=0$ we choose:
\begin{align*}
u_L(x) &= \mathrm{Bi}(0)\mathrm{Ai}(x) - \mathrm{Ai}(0)\mathrm{Bi}(x).
\end{align*}
As for the right condition, well $\mathrm{Ai}(x)$ goes to zero as $x$ approaches infinity and hence:
\begin{align*}
u_R(x) = \mathrm{Ai}(x).
\end{align*}
Next we calculate $W(x)$ which is:
\begin{align*}
W(x) &= u_L(x)u_R'(x)-u_L'(x)u_R(x) \\
&= (\mathrm{Bi}(0)\mathrm{Ai}(x) - \mathrm{Ai}(0)\mathrm{Bi}(x)) \mathrm{Ai}'(x) - (\mathrm{Bi}(0)\mathrm{Ai}'(x) - \mathrm{Ai}(0)\mathrm{Bi}'(x))\mathrm{Ai}(x) \\
&= \mathrm{Bi}(0)\mathrm{Ai}(x)\mathrm{Ai}'(x) - \mathrm{Ai}(0)\mathrm{Bi}(x)\mathrm{Ai}'(x) - \mathrm{Bi}(0)\mathrm{Ai}'(x)\mathrm{Ai}(x) + \mathrm{Ai}(0)\mathrm{Bi}'(x)\mathrm{Ai}(x) \\
&= \mathrm{Ai}(0)(\mathrm{Bi}'(x)\mathrm{Ai}(x)- \mathrm{Bi}(x)\mathrm{Ai}'(x)) \\
&= \dfrac{\mathrm{Ai}(0)}{\pi}
\end{align*}
\cite{nist_dlmf_2026}. Hence the appropriate Green's function is:
\begin{align*}
G(x,y) &= \begin{cases}
\dfrac{u_L(x) u_R(y)}{W(y)}, \hspace{1cm}&&x < y \\
\dfrac{u_L(y) u_R(x)}{W(y)}, &&x > y
\end{cases} \\
&= \begin{cases}
\dfrac{(\mathrm{Bi}(0)\mathrm{Ai}(x) - \mathrm{Ai}(0)\mathrm{Bi}(x)) \pi\mathrm{Ai}(y)}{\mathrm{Ai}(0)}, \hspace{1cm}&&x < y \\
\dfrac{(\mathrm{Bi}(0)\mathrm{Ai}(y) - \mathrm{Ai}(0)\mathrm{Bi}(y)) \pi\mathrm{Ai}(x)}{\mathrm{Ai}(0)}, &&x > y
\end{cases}.
\end{align*}
Hence:
\begin{align*}
u(x) &= \int_{-\infty}^{\infty} G(x, y) f(y) dy.
\end{align*}
$f(y)=y$ only for $y \in [0,\infty]$ and 0 otherwise, hence the $y\in [-\infty, 0]$ part of our integral will be zero.
\begin{align*}
u(x) &= \int_0^{\infty} \begin{cases}
\dfrac{(\mathrm{Bi}(0)\mathrm{Ai}(x) - \mathrm{Ai}(0)\mathrm{Bi}(x)) \pi\mathrm{Ai}(y)y}{\mathrm{Ai}(0)}, \hspace{1cm}&&x < y \\
\dfrac{(\mathrm{Bi}(0)\mathrm{Ai}(y) - \mathrm{Ai}(0)\mathrm{Bi}(y)) \pi\mathrm{Ai}(x)y}{\mathrm{Ai}(0)}, &&x > y
\end{cases} dy \\
&= \int_0^{x} \dfrac{(\mathrm{Bi}(0)\mathrm{Ai}(y) - \mathrm{Ai}(0)\mathrm{Bi}(y)) \pi\mathrm{Ai}(x)y}{\mathrm{Ai}(0)} dy + \int_x^{\infty}
\dfrac{(\mathrm{Bi}(0)\mathrm{Ai}(x) - \mathrm{Ai}(0)\mathrm{Bi}(x)) \pi\mathrm{Ai}(y)y}{\mathrm{Ai}(0)} dy\\
&= \dfrac{\pi\mathrm{Ai}(x)}{\mathrm{Ai}(0)}\int_0^{x} (\mathrm{Bi}(0)\mathrm{Ai}(y) - \mathrm{Ai}(0)\mathrm{Bi}(y)) y dy + \dfrac{(\mathrm{Bi}(0)\mathrm{Ai}(x) - \mathrm{Ai}(0)\mathrm{Bi}(x)) \pi}{\mathrm{Ai}(0)} \int_x^{\infty} \mathrm{Ai}(y)y dy.
\end{align*}
Thanks to the definition of Airy functions $y\mathrm{Ai}(y)$ and $y\mathrm{Bi}(y)$ are equal to $\mathrm{Ai}''(y)$ and hence integrate to $\mathrm{Ai}'(y)$. 
\begin{align*}
u(x) &= \dfrac{\pi\mathrm{Ai}(x)}{\mathrm{Ai}(0)} \left[\mathrm{Bi}(0)\mathrm{Ai}'(y) - \mathrm{Ai}(0)\mathrm{Bi}'(y)\right]_0^x + \dfrac{(\mathrm{Bi}(0)\mathrm{Ai}(x) - \mathrm{Ai}(0)\mathrm{Bi}(x)) \pi}{\mathrm{Ai}(0)} \left[\mathrm{Ai}'(y)\right]_{x}^{\infty} \\
&= \dfrac{\pi\mathrm{Ai}(x)}{\mathrm{Ai}(0)} \left[\mathrm{Bi}(0)\mathrm{Ai}'(x) - \mathrm{Ai}(0)\mathrm{Bi}'(x)-\mathrm{Bi}(0)\mathrm{Ai}'(0)+\mathrm{Ai}(0)\mathrm{Bi}'(0)\right] + \dfrac{(\mathrm{Bi}(0)\mathrm{Ai}(x) - \mathrm{Ai}(0)\mathrm{Bi}(x)) \pi}{\mathrm{Ai}(0)} \left[\lim_{y\rightarrow \infty} \mathrm{Ai}'(y)-\mathrm{Ai}'(x)\right] \\
&= \dfrac{\pi\mathrm{Ai}(x)}{\mathrm{Ai}(0)} \left[\mathrm{Bi}(0)\mathrm{Ai}'(x) - \mathrm{Ai}(0)\mathrm{Bi}'(x)-\mathrm{Bi}(0)\mathrm{Ai}'(0)+\mathrm{Ai}(0)\mathrm{Bi}'(0)\right] - \dfrac{(\mathrm{Bi}(0)\mathrm{Ai}(x) - \mathrm{Ai}(0)\mathrm{Bi}(x)) \pi}{\mathrm{Ai}(0)} \mathrm{Ai}'(x) \\
&= \dfrac{\pi}{\mathrm{Ai}(0)}(\mathrm{Ai}(0)\mathrm{Bi}(x)\mathrm{Ai}'(x)+\mathrm{Ai}(0)\mathrm{Bi}'(0)\mathrm{Ai}(x)-\mathrm{Bi}(0)\mathrm{Ai}'(0)\mathrm{Ai}(x) - \mathrm{Ai}(0)\mathrm{Bi}'(x)\mathrm{Ai}(x)).
\end{align*}
Next we will show this does, indeed, satisfy our original inhomogeneous Airy equation. First we will note that the second and third terms only involve $\mathrm{Ai}(x)$ and constants. Hence they satisfy the homogeneous Airy equation, $u''-xu=0$. So we only need to substitute the first and fourth terms (which together we will call $u_{1,4}(x)$) into the equation to test whether $u_{1,4}''-xu_{1,4}=x$. Rewriting $u_{1,4}$ gives:
\begin{align*}
u_{1,4} &= \dfrac{\pi}{\mathrm{Ai}(0)} (\mathrm{Ai}(0)\mathrm{Bi}(x)\mathrm{Ai}'(x) - \mathrm{Ai}(0)\mathrm{Bi}'(x)\mathrm{Ai}(x)) \\
&= \pi(\mathrm{Bi}(x)\mathrm{Ai}'(x) - \mathrm{Bi}'(x)\mathrm{Ai}(x)).
\end{align*}
Hence $u_{1,4}'$ is:
\begin{align*}
u'_{1,4} &= \pi(\mathrm{Bi}'(x)\mathrm{Ai}'(x) + \mathrm{Bi}(x)\mathrm{Ai}''(x) - \mathrm{Bi}''(x)\mathrm{Ai}(x) - \mathrm{Bi}'(x)\mathrm{Ai}'(x)) \\
&= \pi(\mathrm{Bi}(x)\mathrm{Ai}''(x) - \mathrm{Bi}''(x)\mathrm{Ai}(x)).
\end{align*}
By definition, $\mathrm{Ai}''(x)=x\mathrm{Ai}(x)$ and $\mathrm{Bi}''(x)=x\mathrm{Bi}(x)$. Hence:
\begin{align*}
u'_{1,4} &= \pi x(\mathrm{Bi}(x)\mathrm{Ai}(x) - \mathrm{Bi}(x)\mathrm{Ai}(x)) \\
&= 0.
\end{align*}
Hence $u_{1,4}$ is a constant and $u''_{1,4}$ will also be zero. Interestingly, if we substitute $u_{1,4}$ into Wolfram Alpha and specify $x=0$ we get $-\dfrac{1}{\pi}$ for the bracketed expression. Hence $u_{1,4}=-1$. Hence:
\begin{align*}
u''_{1,4}-xu_{1,4} &= -x(-1) \\
&= x.
\end{align*}
Which matches the RHS of our inhomogeneous Airy equation. 