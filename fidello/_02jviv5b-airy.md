##### Example: Airy equation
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
Which allows us to calculate our differentiation matrix for $x$. It will simply be:
\begin{align*}
\mathbf{D}_x &= \mathbf{Diag}\left(\dfrac{(1-y_i)^2}{2L}\right)\mathbf{D}_y.
\end{align*}
$\mathbf{D}_x$ is the differentiation matrix with respect to $x$ and $\mathbf{D}_y$ is the differentiation matrix with respect to $y$. $\mathbf{Diag}\left(\dfrac{(1-y_i)^2}{2L}\right)$ represents a matrix with $\dfrac{(1-y_i)^2}{2L}$ on its diagonal and $0$ in all other entries. To clarify what I mean, I will show you what this matrix looks like:
\begin{align*}
\mathbf{Diag}\left(\dfrac{(1-y_i)^2}{2L}\right) &= \begin{bmatrix}
\dfrac{(1-y_0)^2}{2L} & 0 & 0 & 0 & ... & 0 \\
0 & \dfrac{(1-y_1)^2}{2L} & 0 & 0 & ... & 0 \\
0 & 0 & \dfrac{(1-y_2)^2}{2L} & 0 & ... & 0 \\
... & ... & ... & ... & ... & ... \\
0 & 0 & 0 & 0 & ... & \dfrac{(1-y_n)^2}{2L}
\end{bmatrix}.
\end{align*}
Why do we left-multiply $\mathbf{D}_y$ by this matrix? Well, if you manually calculate the matrix product between these matrices you will find that each row of $\mathbf{D}_y$ (which corresponds to a different value of $y_i$) is multiplied by the corresponding value of $\dfrac{(1-y_i)^2}{2L}$. This is the matrix analogue to our expression for $\dfrac{d}{dx}$ in terms of $y$.

Hence we will be solving the matrix equation:
\begin{align*}
\left(\mathbf{D}_x^2 - \mathbf{Diag}{(x_i)}\right)\mathbf{u} &= \mathbf{0}.
\end{align*}
Where $\mathbf{0}$ denotes a column vector of just zeros. Although, we will need to remove two rows from this matrix equation and replace them with rows to impose our boundary conditions. Say these rows are rows 1 and $n+1$, which correspond to $x_0$ and $x_n$. Say we call $\mathbf{A}=\mathbf{D}_x^2 - \mathbf{Diag}{(x_j)}$. Then the edits we make to impose our boundary conditions will be setting $A_{1,1} = 1$ and all remaining entries in the first row of $\mathbf{A}$ will be $0$. As for $A_{n+1,n+1}=1$ and all other entries in the $n+1$th row of $\mathbf{A}$ will be zero. 

Code Listing \coderef{chebyshev} was used to solve our Airy equation ODE.

\codelisting{chebyshev}{Solution to the Airy equation via Chebyshev spectral method.}{./code/chebyshev}{fidello/code/chebyshev.jl}
\output{./code/chebyshev}

The condition number of our matrix $A$ ($=\mathbf{D}_x^2 - \mathbf{Diag}{(x_i)}$) was 15522.6. Which is much smaller than the matrices we obtained for the fourth and tenth-order finite difference method. 

Code Listing \coderef{galerkinairy} was used to implement the Galerkin method for solving Equation \eqref{airy}. In this method, we use the test function $v_j=(1-y^2)T_j(y)$ where $j=0,1,2,3,...,n-2$. Why the $1-y^2$ factor? Interestingly, it improves the condition number of the matrix we get. Why only up to $n-2$? With our transformation, our Equation \eqref{airy} becomes, in terms of $y$:
\begin{align*}
\dfrac{(1-y)^2}{2L} \dfrac{d}{dy} \left( \dfrac{(1-y)^2}{2L} \dfrac{du}{dy} \right) - L\dfrac{1+y}{1-y}u &= 0 \\
\left(\dfrac{(1-y)^2}{2L}\right)^2 u''(y) - \dfrac{(1-y)^3}{2L^2}u'(y) - L\dfrac{1+y}{1-y}u &= 0 \\
\dfrac{(1-y)^4}{4L^2} u''(y) - \dfrac{(1-y)^3}{2L^2}u'(y) - L\dfrac{1+y}{1-y}u &= 0.
\end{align*}
Remember we have two additional conditions &mdash; from our boundary conditions &mdash; to impose on our solution. Specifically, we solve:
\begin{align*}
\langle (1-y^2) T_j | \sum_{i=0}^n \left(\dfrac{(1-y)^4}{4L^2}T''_i(y) - \dfrac{(1-y)^3}{2L^2}T'_i(y) - L \dfrac{1+y}{1-y}T_i(y)\right)a_i \rangle &= 0 \\
\sum_{i=0}^n \int_{-1}^1 \dfrac{(1-y^2) T_j(y)\left(\dfrac{(1-y)^4}{4L^2}T''_i(y) - \dfrac{(1-y)^3}{2L^2}T'_i(y) - L \dfrac{1+y}{1-y}T_i(y)\right)}{\sqrt{1-y^2}}a_i dy &= 0 \\
\sum_{i=0}^n \int_{-1}^1 \sqrt{1-y^2} T_j(y)\left(\dfrac{(1-y)^4}{4L^2}T''_i(y) - \dfrac{(1-y)^3}{2L^2}T'_i(y) - L \dfrac{1+y}{1-y}T_i(y)\right)a_i dy &= 0.
\end{align*}
If we define:
\begin{align}
A_{i,j} &= \int_{-1}^1 T_i(y)\sqrt{1-y^2}\left(\dfrac{(1-y)^4}{4L^2}T''_j(y) - \dfrac{(1-y)^3}{2L^2}T'_j(y) - L \dfrac{1+y}{1-y}T_j(y)\right)dy \label{Aij}\\
b_i &= 0, \hspace{0.1cm}i\in\{0, 1, 2, ..., n-2\}, j\in\{0, 1, 2, ..., n\}.\nonumber
\end{align}
Whereas for the boundary conditions we have:
\begin{align*}
A_{n-1,j} &= T_j(-1) \\
A_{n, j} &= T_j(1) \\
b_{n-1} &= \mathrm{Ai}(0) \\
b_{n} &= 0.
\end{align*}
Applying the Galerkin method hence boils down to solving the matrix equation:
\begin{align*}
\mathbf{A} \mathbf{a} &= \mathbf{b}.
\end{align*}
Alternatively, we can rearrange our system to yield the grid values at the extrema grid points:
\begin{align*}
\mathbf{a} &= \mathbf{T}^{-1} \mathbf{u} \\
\mathbf{A} \mathbf{T}^{-1}\mathbf{u} &= \mathbf{b}.
\end{align*}

An important question arises from Equation \eqref{Aij}: how do we calculate the integrals involved? Well, this is where we apply Chebyshev-Gauss quadrature. In Chebyshev-Gauss quadrature, we apply the formula:
\begin{align*}
\int_{-1}^1 \dfrac{f(y)}{\sqrt{1-y^2}} dy &\approx \dfrac{\pi}{n}\sum_{i=1}^n f(y_i).
\end{align*}
Where $x_i$ are the zeros of the $n$th Chebyshev polynomial of the first kind. Hence:
\begin{align*}
A_{i,j} &= \dfrac{\pi}{n}\sum_{k=1}^n T_i(y_k)(1-y_k^2)\left(\dfrac{(1-y_k)^4}{4L^2}T''_j(y_k) - \dfrac{(1-y_k)^3}{2L^2}T'_j(y_k) - L \dfrac{1+y_k}{1-y_k}T_j(y_k)\right) \hspace{0.1cm}\forall i\in \{0, 1, 2, ..., n-2\}, j\in \{0, 1, 2, ..., n\}.
\end{align*}

\codelisting{galerkinairy}{Galerkin method-based solution to Airy equation.}{./code/galerkinairy}{fidello/code/galerkinairy.jl}
\output{./code/galerkinairy}

As we can see from the above output, $\mathbf{A}$ has a condition number of about 70. When I opted for $v_j=T_j(y)$, the condition number was about $5.6\times 10^6$. Which suggests that $v_j=(1-y^2)T_j$ provides substantial numerical stability advantages.