##### Example: Airy equation solution via Galerkin method
Code Listing \coderef{galerkinairy} was used to implement the Galerkin method for solving Equation \eqref{airy}. In this method, we use the test function $v_j=(1-y^2)T_j(y)$ where $j=0,1,2,3,...,n-2$. Why the $1-y^2$ factor? Interestingly, it improves the condition number of the matrix we get. We will cover how later. Why only up to $n-2$? With our transformation, our Equation \eqref{airy} becomes, in terms of $y$:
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

An important question arises from Equation \eqref{Aij}: how do we calculate the integrals involved? Well, this is where we apply Chebyshev-Gauss quadrature. Chebyshev-Gauss quadrature is a type of Gaussian quadrature, which are schemes for numerically integrating functions using techniques that are exact for polynomials of degree $2n-1$ or below. In Chebyshev-Gauss quadrature, we apply the formula:
\begin{align*}
\int_{-1}^1 \dfrac{f(y)}{\sqrt{1-y^2}} dy &\approx \dfrac{\pi}{n}\sum_{i=1}^n f(y_i).
\end{align*}
Where $y_i$ are the zeros of the $n$th Chebyshev polynomial of the first kind. These zeros are given by:
\begin{align*}
y_i = \cos\left(\dfrac{(2i-1)\pi}{2n}\right), \hspace{0.1cm}i\in\{1,2,3,...,n\}.
\end{align*}
This brings us to why there is a factor of $1-y^2$ in our test functions. Due to how we have transformed our problem from $y\in [-1,1]$ to $x\in [0,\infty)$, combined with our weight function being $\dfrac{1}{\sqrt{1-y^2}}$ we have singularities at the endpoints (points where our integrand becomes undefined), so it is useful to address these singularities by multiplying by $1-y^2$ (which is zero at the endpoints). Hence:
\begin{align*}
A_{i,j} &= \dfrac{\pi}{n}\sum_{k=1}^n T_i(y_k)(1-y_k^2)\left(\dfrac{(1-y_k)^4}{4L^2}T''_j(y_k) - \dfrac{(1-y_k)^3}{2L^2}T'_j(y_k) - L \dfrac{1+y_k}{1-y_k}T_j(y_k)\right) \hspace{0.1cm}\forall i\in \{0, 1, 2, ..., n-2\}, j\in \{0, 1, 2, ..., n\}.
\end{align*}

\codelisting{galerkinairy}{Galerkin method-based solution to Airy equation.}{./code/galerkinairy}{fidello/code/galerkinairy.jl}
\output{./code/galerkinairy}

As we can see from the above output, $\mathbf{A}$ has a condition number of about 70. When I opted for $v_j(y)=T_j(y)$, the condition number was about $5.6\times 10^6$. As for $v_j=(1-y)T_j(y)$ (which just addresses the $y=1$ and $x=\infty$ singularity) it gave the condition number of $33,575.5$. Which suggests that $v_j(y)=(1-y^2)T_j(y)$ is optimal from a numerical stability perspective.