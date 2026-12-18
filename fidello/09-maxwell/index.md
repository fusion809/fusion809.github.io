@def hassim=false;
@def title="Electromagnetism and Maxwell's equations — Fidello"
@def mintoclevel=1

Given I have covered the differential side of vector calculus, I thought I should provide a brief introduction to Maxwell's equations which utilize divergence and curl. In differential vector form, Maxwell's equations are:

\begin{align}
\nabla \times \mathbf{E} &= -\dfrac{\partial \mathbf{B}}{\partial t} \label{curlE}\\
\nabla \cdot \mathbf{E} &= \frac{\rho}{\varepsilon} \label{divE}\\
\nabla \times \mathbf{B} &= \mu \mathbf{j} + \mu \varepsilon \dfrac{\partial \mathbf{E}}{\partial t} \label{curlB}\\
\nabla \cdot \mathbf{B} &= 0 \label{divB}
\end{align}
\cite{nave_maxwell_1999}. Where $\mathbf{E}$ is a vector representing the electric field, $\mathbf{B}$ is a vector representing the magnetic field, $\mathbf{j}$ is the electric current density vector, $\rho$ is the electric charge density, $\varepsilon$ is the dielectric permittivity and $\mu$ is the magnetic permeability. Equations \eqref{curlE} and \eqref{divB} are both homogeneous; Equations \eqref{divE} and \eqref{curlB} are inhomogeneous \cite{palmer_s8_2010}{likharev_9_2021}.

In integral form, they are:
\begin{align*}
\oint_C \mathbf{E} \cdot d\mathbf{r} &= -\dfrac{d\phi_B}{dt} \\
\iint_S \mathbf{E} \cdot d\mathbf{S} &= \dfrac{q}{\varepsilon} \\
\oint_C \mathbf{B} \cdot d\mathbf{r} &= \mu i + \mu \varepsilon \dfrac{\partial}{\partial t} \iint_S \mathbf{E} \cdot d\mathbf{S} \\
\iint_S \mathbf{B} \cdot d\mathbf{S} &= 0
\end{align*}
where $i$ is electric current and $q$ is electric charge \cite{nave_maxwell_1999}.

There is also a tensor formulation of Maxwell's equations \cite{likharev_9_2021}{palmer_s8_2010}. To introduce them we need to define the four-vector electromagnetic potential:
\begin{align*}
(A^{\mu}) &= \left(\dfrac{\phi}{c}, \mathbf{A}\right)
\end{align*}
\cite{likharev_9_2021}{palmer_s8_2010}{25}. Where $\phi$ is the electric (scalar) potential, $c$ is the speed of light in a vacuum, and $\mathbf{A}$ is the magnetic vector potential. It is related to the magnetic field vector through the equation $\nabla \times \mathbf{A} = \mathbf{B}$ \cite{feynman_ch_1964}. The electromagnetic field strength tensor can be denoted as:
\begin{align*}
F^{\mu\nu} &= \partial^{\mu}A^{\nu} - \partial^{\nu}A^{\mu}
\end{align*}
\cite{palmer_s8_2010}{25}. If we define:
\begin{align*}
\epsilon^{\mu \nu \alpha \beta} = \begin{cases}
1, \hspace{0.1cm}&\iff \mu\nu\alpha\beta\hspace{0.1cm}\mathrm{are\hspace{0.1cm}an\hspace{0.1cm}even\hspace{0.1cm}reordering\hspace{0.1cm}of\hspace{0.1cm}}\{0,1,2,3\} \\
-1, &\iff \mu\nu\alpha\beta\hspace{0.1cm}\mathrm{are\hspace{0.1cm}an\hspace{0.1cm}odd\hspace{0.1cm}reordering\hspace{0.1cm}of\hspace{0.1cm}}\{0,1,2,3\} \\
0, &\iff\hspace{0.1cm}\mathrm{any\hspace{0.1cm}two\hspace{0.1cm}or\hspace{0.1cm}more\hspace{0.1cm}indices\hspace{0.1cm}are\hspace{0.1cm}equal}.
\end{cases}
\end{align*}
What is an even reordering of $\{0,1,2,3\}$? Any reordering that can be achieved with only an even number of swaps between the numbers. For instance $\{1,0,2,3\}$ would be an odd reordering as it requires just one swap. Whereas $\{1,2,0,3\}$ would be an even reordering because it took two swaps to achieve it. Then we can define the dual electromagnetic field tensor as:
\begin{align*}
G^{\mu\nu} &= \dfrac{1}{2} \epsilon^{\mu \nu \alpha \beta} F_{\alpha \beta}
\end{align*}
\cite{fitzpatrick_dual_2006}. Then we can write Maxwell's equations as:
\begin{align}
\partial_{\mu} F^{\mu\nu} &= \mu j^{\nu} \label{inhomtens}\\
\partial_{\mu} G^{\mu\nu} &= 0 \label{homtens}
\end{align}
\cite{likharev_9_2021}. Where $(j^{\nu})=(\rho c, \mathbf{j})$ \cite{likharev_9_2021}. Equation \eqref{inhomtens} is the tensor formulation of the inhomogeneous Maxwell's equations (Equations \eqref{divE} and \eqref{curlB}), while equation \eqref{homtens} is the tensor formulation of the homogeneous Maxwell's equations (Equations \eqref{curlE} and \eqref{divB}).

\toc
\includemd{fidello/09-maxwell/_i-waves.md}
