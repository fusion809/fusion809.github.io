@def hassim=false;
@def title="Quantum field theory — Fidello"
@def mintoclevel=1

Lagrangians, Hamiltonians and actions also appear in quantum field theory, including The Standard Model of particle physics. In fact, if you want to see a dauntingly long and complex Lagrangian, Google The Standard Model Lagrangian.

## Lagrangian field theory
Lagrangian field theory is an integral part of quantum field theory. In it, we describe fields for particles and waves instead of the position of the components of our system and we write our Lagrangian density in terms of these fields. We will denote our field with $\phi$. The Lagrangian density can be integrated on space to get the Lagrangian. That is, if $L$ is the Lagrangian and $\mathcal{L}$ is the Lagrangian density:
\begin{align*}
L &= \int_{\mathbb{R}^3} \mathcal{L}(\phi, \partial_\mu \phi, \mathbf{x}, t) d^3 x.
\end{align*}
This does not really matter, however, as the Euler-Lagrange equations for Lagrangian field theory involve the Lagrangian density not the Lagrangian itself. As for the action it is:
\begin{align*}
S &= \int_{\mathbb{R}^4} \mathcal{L}(\phi, \partial_{\mu} \phi, \mathbf{x}, t) d^4 x.
\end{align*}
Specifically, they are:
\begin{align}
\partial_{\mu} \dfrac{\partial \mathcal{L}}{\partial (\partial_\mu \phi)} - \dfrac{\partial \mathcal{L}}{\partial \phi} &= 0.\label{ELEFT}
\end{align}
Where $\partial_\mu \phi = \dfrac{\partial \phi}{\partial x^{\mu}}$. One of the simplest Lagrangian densities in quantum field theory is the Klein-Gordon Lagrangian density:
\begin{align*}
\mathcal{L} &= \dfrac{1}{2} \partial_{\mu} \phi \partial^{\mu} \phi - \dfrac{m^2 c^2\phi^2}{2\hbar^2} \\
&= \dfrac{1}{2} \eta^{\mu\nu} \partial_{\mu} \phi \partial_{\nu} \phi - \dfrac{m^2 c^2\phi^2}{2\hbar^2}.
\end{align*}
Applying the Equation \eqref{ELEFT} yields:
\begin{align*}
\dfrac{\partial \mathcal{L}}{\partial (\partial_\mu \phi)} &= \eta^{\mu\nu} \partial_{\nu} \phi \\
&= \partial^{\mu} \phi.
\end{align*}
Hence:
\begin{align*}
\partial_{\mu} \dfrac{\partial \mathcal{L}}{\partial (\partial_\mu \phi)} &= \partial_{\mu} \partial^{\mu} \phi \\
&= \Box \phi.
\end{align*}
As for the other term in Equation \eqref{ELEFT}, we have:
\begin{align*}
\dfrac{\partial \mathcal{L}}{\partial \phi} &= -\dfrac{m^2 c^2}{2\hbar^2}(2\phi) \\
&= -\dfrac{m^2 c^2}{\hbar^2} \phi.
\end{align*}
Plugging these into Equation \eqref{ELEFT} yields:
\begin{align*}
\Box \phi + \dfrac{m^2c^2}{\hbar^2} \phi &= 0.
\end{align*}
Which is the Klein-Gordon equation which describes spin-zero particles. It is one of the easiest field equations in all of quantum field theory to derive and not just using the Euler-Lagrange equation. When quantum mechanics was first formulated in the 1920s, it was not made relativistic. The spatial part of \schrod's Equation is obtained by substituting the momentum operator $\hat{p}=i\hbar \nabla$ into the Hamiltonian:
\begin{align*}
H &= \dfrac{p^2}{2m} + V(\mathbf{x}).
\end{align*}
This substitution gives us the Hamiltonian operator:
\begin{align*}
\hat{H} &= -\dfrac{\hbar^2}{2m} \nabla^2 + V(\mathbf{x}) \\
&= -\dfrac{\hbar^2}{2m} \Delta + V(\mathbf{x}).
\end{align*}
As for the temporal (time) side of the \schrod Equation, it is obtained using the energy operator $\hat{E}=i\hbar \frac{\partial}{\partial t}$ and applying it to the wavefunction $\psi$. 

Whereas the Klein-Gordon equation derives from substituting $\hat{p}$ and $\hat{E}$ into the relativistic energy-momentum relation and multiplying by $\phi$:
\begin{align*}
E^2 &= p^2c^2 + m^2c^4.
\end{align*}
\begin{align*}
\left(i\hbar \dfrac{\partial}{\partial t}\right)^2 \phi &= [(i\hbar \nabla)^2c^2 + m^2c^4]\phi \\
-\hbar^2 \dfrac{\partial^2}{\partial t^2} \phi &= -\hbar^2 \nabla^2 c^2\phi + m^2c^4 \phi \\
0 &= \hbar^2 \left(\dfrac{\partial^2}{\partial t^2}-c^2\nabla^2\right)\phi + m^2c^4 \phi.
\end{align*}
Dividing $c^2 \hbar^2$ and switching sides:
\begin{align*}
\left(\dfrac{1}{c^2} \dfrac{\partial^2}{\partial t^2}-\nabla^2\right) \phi + \dfrac{m^2c^2}{\hbar^2} \phi &=0 \\
\Box \phi + \dfrac{m^2 c^2}{\hbar^2} \phi &= 0.
\end{align*}
