### Example: Airy equation on semi-infinite domain
Say we wish to solve:
\begin{align}
u''-xu &= 0 \label{airy}
\end{align}
on $x\in[0,\infty)$. The exact solution to this differential equation is:
\begin{align*}
u(x) &= C_1 \mathrm{Ai}(x) + C_2 \mathrm{Bi}(x).
\end{align*}
Where $\mathrm{Ai}(x)$ and $\mathrm{Bi}(x)$ are Airy functions, which are actually defined as the solution to this exact ODE. Say we have the boundary conditions $u(0)=\mathrm{Ai}(0)$ and $u(\infty)=0$. Then the solution would be $u(x)=\mathrm{Ai}(x)$. This is because:
\begin{align*}
\lim_{x\rightarrow \infty} \mathrm{Bi}(x) = \infty
\end{align*}
and:
\begin{align*}
\lim_{x\rightarrow \infty} \mathrm{Ai}(x)=0.
\end{align*}
Then to transform our grid points from $[-1,1]$ to $[0,\infty]$ we will use the transformation (where $y$ are our Chebyshev grid points and $x$ is our semi-infinite domain grid points):
\begin{align*}
x &= L \dfrac{1+y}{1-y}.
\end{align*}
Where $L$ is a parameter we might need to fine tune to get the best approximation. Hence:
\begin{align*}
\dfrac{d}{dx} &= \dfrac{dy}{dx} \dfrac{d}{dy} \\
&= \dfrac{1}{\dfrac{dx}{dy}} \dfrac{d}{dy} \\
&= \dfrac{1}{x'(y)} \dfrac{d}{dy} \\
&= \dfrac{1}{\dfrac{L[(1-y)+(1+y)]}{(1-y)^2}} \dfrac{d}{dy} \\
&= \dfrac{1}{\dfrac{2L}{(1-y)^2}} \dfrac{d}{dy} \\
&= \dfrac{(1-y)^2}{2L} \dfrac{d}{dy}.
\end{align*}