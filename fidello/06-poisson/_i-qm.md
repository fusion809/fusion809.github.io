# Connection to quantum mechanics
In quantum mechanics, there is a similar construct called the commutator. Say, we have two operators $\hat{A}$ and $\hat{B}$, then the commutator is defined as
\begin{align*}
[\hat{A}, \hat{B}] &= \hat{A}\hat{B} - \hat{B}\hat{A}.
\end{align*}
Interestingly, if in classical mechanics we have two quantities $A$ and $B$ that we can replace with operators in quantum mechanics, which we will call $\hat{A}$ and $\hat{B}$ then the Poisson bracket and commutator are linked as follows:
\begin{align*}
\{A, B\} &= \dfrac{1}{i\hbar}\langle [\hat{A}, \hat{B}]\rangle
\end{align*}
\cite{lancaster_quantum_2014}{52}. Here we used $\langle ... \rangle$ to denote the expectation variable of an operator. In quantum mechanics, the expectation value of an operator is calculated using the wave function $\psi$ as:
\begin{align*}
\langle A \rangle &= \langle \psi | \hat{A} | \psi \rangle \\
&= \int_{\mathbb{R}^3} \psi^{*}(\mathbf{x}) \hat{A} \psi(\mathbf{x}) d^3 x.
\end{align*}
Where $\psi^{*}$ is the complex conjugate of $\psi$ and the integral is taken over all space.