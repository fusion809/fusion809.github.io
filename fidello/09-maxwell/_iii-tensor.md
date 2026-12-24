# Tensor form
There is also a tensor formulation of Maxwell's equations \cite{likharev_9_2021}{palmer_s8_2010}. To introduce them we need to define the four-vector electromagnetic potential:
\begin{align*}
(A^{\alpha}) &= \left(\dfrac{\phi}{c}, \mathbf{A}\right)
\end{align*}
\cite{likharev_9_2021}{palmer_s8_2010}{25}. Where $\phi$ is the electric (scalar) potential, $c$ is the speed of light in a vacuum, and $\mathbf{A}$ is the magnetic vector potential. It is related to the magnetic field vector through the equation $\nabla \times \mathbf{A} = \mathbf{B}$ \cite{feynman_ch_1964}. The electromagnetic field strength tensor can be denoted as:
\begin{align*}
F^{\alpha\beta} &= \partial^{\alpha}A^{\beta} - \partial^{\beta}A^{\alpha}
\end{align*}
\cite{palmer_s8_2010}{25}. If we define what is known as the Levi-Civita symbol (note that we did not call it a tensor as technically speaking it does not satisfy the covariance/contravariance properties of tensors \cite{palmer_s8_2010}{26}{carroll_lecture_1997}{51}):
\begin{align*}
\epsilon^{\alpha \beta \lambda \omega} = \begin{cases}
1, \hspace{0.1cm}&\iff \alpha\beta\lambda\omega\hspace{0.1cm}\mathrm{are\hspace{0.1cm}an\hspace{0.1cm}even\hspace{0.1cm}reordering\hspace{0.1cm}of\hspace{0.1cm}}\{0,1,2,3\} \\
-1, &\iff \alpha\beta\lambda\omega\hspace{0.1cm}\mathrm{are\hspace{0.1cm}an\hspace{0.1cm}odd\hspace{0.1cm}reordering\hspace{0.1cm}of\hspace{0.1cm}}\{0,1,2,3\} \\
0, &\iff\hspace{0.1cm}\mathrm{any\hspace{0.1cm}two\hspace{0.1cm}or\hspace{0.1cm}more\hspace{0.1cm}indices\hspace{0.1cm}are\hspace{0.1cm}equal}
\end{cases}
\end{align*}
\cite{palmer_s8_2010}{26}{crowell_4_2017}. What is an even reordering of $\{0,1,2,3\}$? Any reordering that can be achieved with only an even number of swaps between the numbers. For instance $\{1,0,2,3\}$ would be an odd reordering as it requires just one swap. Whereas $\{1,2,0,3\}$ would be an even reordering because it took two swaps to achieve it. Then we can define the dual electromagnetic field tensor as:
\begin{align*}
G^{\alpha\beta} &= \dfrac{1}{2} \epsilon^{\alpha \beta \lambda \omega} F_{\lambda \omega}
\end{align*}
\cite{fitzpatrick_dual_2006}. Then we can write Maxwell's equations as:
\begin{align}
\partial_{\alpha} F^{\alpha\beta} &= \mu j^{\beta} \label{inhomtens}\\
\partial_{\alpha} G^{\alpha\beta} &= 0 \label{homtens}
\end{align}
\cite{likharev_9_2021}. Where $(j^{\beta})=(\rho c, \mathbf{j})$ \cite{likharev_9_2021}. Equation \eqref{inhomtens} is the tensor formulation of the inhomogeneous Maxwell's equations (Equations \eqref{divE} and \eqref{curlB}), while equation \eqref{homtens} is the tensor formulation of the homogeneous Maxwell's equations (Equations \eqref{curlE} and \eqref{divB}). One major advantage of formulating them with tensors is that they are Lorentz invariant, which means they stay the same for all observers in inertial reference frames. 

I should clarify these equations are Maxwell's equations in flat spacetime. In curved spacetime, we replace partial derivatives with covariant derivatives \cite{chen_introduction_2026}{274}. Hence they become:
\begin{align}
\nabla_{\alpha} F^{\alpha\beta} &= \mu j^{\beta} \label{inhomctens}\\
\nabla_{\alpha} G^{\alpha\beta} &= 0 \label{homctens}
\end{align}
\cite{chen_introduction_2026}{275}.