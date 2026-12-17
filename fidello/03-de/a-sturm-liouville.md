@def hassim=false;
@def title="Sturm-Liouville problems — Differential equations — Fidello"
@def mintoclevel=1

Sturm-Liouville problems, in general, are of the form \cite{trench_132_2024}:
\begin{align}
\dfrac{d}{dx}\left[p(x) \dfrac{dy}{dx}\right] + q(x)y &= -\lambda r(x) y. \label{SLP}
\end{align}
Where $p>0$, $r\geq 0$. $r(x)$ is referred to as the *weight* function. There are also boundary conditions imposed as part of a Sturm-Liouville problem, namely \cite{lebl_51_2025}:
\begin{align*}
\alpha_1 y(a) -\alpha_2 y'(a) &= 0 \\
\beta_1 y(b) + \beta_2 y'(b) &= 0.
\end{align*}
Where $\alpha_1$ and $\alpha_2$ cannot both be simultaneously zero and nor can $\beta_1$ and $\beta_2$. $\lambda$ can take on a set of discrete values, which are called eigenvalues. Each eigenvalue corresponds to a different solution $y$ which is called the corresponding eigenfunction. We usually order the eigenvalues, and the corresponding eigenfunctions, by the absolute value of the eigenvalue in ascending order. So the first eigenvalue is the one with the smallest absolute value and the first eigenfunction is the eigenfunction corresponding to the eigenvalue with the lowest absolute value. 

An interesting quality of eigenfunctions is that they are orthogonal (similarly to the eigenvectors of a matrix). That means that:
\begin{align*}
\langle y_m | y_n \rangle &= \int_a^b y_m y_n r(x) dx \\
&= c_m \delta_{mn}.
\end{align*}
Where $c_m$ is some constant and $\langle y_m | y_n \rangle$ is called the inner product between $y_m$ and $y_n$. If $c_m=1$ for all $m$, then the eigenfunctions are said to be orthonormal. Interestingly, the dot product between two vectors is also referred to as the inner product. There are a lot of parallels between Sturm-Liouville theory and the study of matrices and vectors. 

I thought I would cover Sturm-Liouville problems here as they are relevant to the separation of variables technique for solving several physically-relevant partial differential equations like the heat equation, wave equation and Schrödinger's equation. Further, the eigenfunctions of some Sturm-Liouville problems are useful when employed in spectral methods to approximate the solution to differential equations for which exact solutions are not possible. 

I should also clarify that while Sturm-Liouville problems are linear and homogeneous by their very nature, many do not have exact solutions. This is actually part of why in quantum mechanics there is a rather flexible technique for approximating the solution to the Schrödinger equation when an exact solution is elusive. This technique is called perburbation theory and it actually employs a power series. 

# Hilbert space
I thought I should also introduce to you the concept of a Hilbert space at this point, as the eigenfunctions of a Sturm-Liouville function are said to exist within a Hilbert space and this terminology comes up a lot in quantum mechanics \cite{mcmahon_demystified_2005}{100}.

Before I cover Hilbert spaces specifically, I should cover a vector space. A vector space is essentially a space where vectors exist and the vectors in this space must satisfy several conditions regarding addition, subtract and multiplication by scalars \cite{weisstein_vector_2026}. An example is $\mathbb{R}^n$, which is $n$-dimensional Euclidean space. In this space, vectors are defined as lists of $n$ real numbers. For instance, in $\mathbb{R}^3$, $(1,5,6)$ would be an example of a vector. Functions can also be thought of as vectors, as they also fulfill the addition, subtraction and multiplication by scalar conditions of vector spaces. Consequently, functions are a part of some vector spaces. 

Hilbert spaces are vector spaces over real or complex numbers that have an inner product defined on them and hence a concept of length known as the norm \cite{weisstein_hilbert_2026}. The norm of a vector is the square root of the inner product between the vector and itself \cite{weisstein_hilbert_2026}. They also include function spaces like $L^2$, which spans all real and complex-valued functions that take real inputs \cite{weisstein_hilbert_2026}.

---

← [Differential equations](/fidello/03-de/) | [Differential equations](/fidello/03-de/) | [Analytical solution methods](/fidello/03-de/b-analytic/) →
