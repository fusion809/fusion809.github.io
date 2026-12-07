# Electromagnetism and Maxwell's equations
Given I have covered the differential side of vector calculus, I thought I should provide a brief introduction to Maxwell's equations which utilize divergence and curl.

\begin{align*}
\nabla \times \mathbf{E} &= -\frac{\partial \mathbf{B}}{\partial t} \\
\nabla \cdot \mathbf{E} &= \frac{\rho}{\varepsilon} \\
\nabla \times \mathbf{B} &= \mu \mathbf{J} + \mu \varepsilon \frac{\partial \mathbf{E}}{\partial t} \\
\nabla \cdot \mathbf{B} &= 0
\end{align*}
Where $\mathbf{E}$ is a vector representing the electric field, $\mathbf{B}$ is a vector representing the magnetic field, $\mathbf{J}$ is the electric current density vector, $\rho$ is the electric charge density, $\varepsilon$ is the dielectric permittivity and $\mu$ is the magnetic permeability. 

## Electromagnetic waves
In empty space, $\rho=0$ and $\mathbf{J}=\mathbf{0}$ as there is no electric charge and current. As for $\mu$ and $\varepsilon$ they become $\mu_0$ and $\varepsilon_0$ to represent their counterparts in empty space. Hence our equations become:
\begin{align}
\nabla \times \mathbf{E} &= -\frac{\partial \mathbf{B}}{\partial t} \label{curlE}\\
\nabla \cdot \mathbf{E} &= 0 \label{divE}\\
\nabla \times \mathbf{B} &= \mu_0 \varepsilon_0 \dfrac{\partial \mathbf{E}}{\partial t} \label{curlB}\\
\nabla \cdot \mathbf{B} &= 0. \label{divB}
\end{align}
Taking the curl of Equation \eqref{curlE} yields:
\begin{align}
\nabla \times (\nabla \times \mathbf{E}) &= \nabla \times \left( -\frac{\partial \mathbf{B}}{\partial t} \right) \nonumber \\
&= -\dfrac{\partial}{\partial t} (\nabla \times \mathbf{B}) \nonumber \\
&= -\dfrac{\partial}{\partial t} \left(\mu_0 \varepsilon_0 \dfrac{\partial \mathbf{E}}{\partial t}\right) \nonumber \\
&= -\mu_0 \varepsilon_0 \dfrac{\partial^2 \mathbf{E}}{\partial t^2}.\label{MaxWave}
\end{align}
As for our left-hand side, we will apply the identity that $\nabla \times \nabla \times \mathbf{F} = \nabla (\nabla \cdot \mathbf{F}) - \nabla^2 \mathbf{F}$.
\begin{align*}
\nabla \times (\nabla \times \mathbf{E}) &= \nabla (\nabla \cdot \mathbf{E}) - \nabla^2 \mathbf{E}.
\end{align*}
Hence using Equation \eqref{divE} we get:
\begin{align*}
\nabla \times (\nabla \times \mathbf{E}) &= \nabla (0) - \nabla^2 \mathbf{E} \\
&= -\nabla^2 \mathbf{E}.
\end{align*}
Remembering that $\nabla^2 = \Delta$, the Laplacian, Equation \eqref{MaxWave} becomes:
\begin{align}
-\Delta \mathbf{E} &= -\mu_0 \varepsilon_0 \dfrac{\partial^2 \mathbf{E}}{\partial t^2} \nonumber \\
\Delta \mathbf{E} &= \mu_0 \varepsilon_0 \dfrac{\partial^2 \mathbf{E}}{\partial t^2}. \label{MaxWave2}
\end{align}
The wave equation is:
\begin{align*}
\Delta u &= \frac{1}{c^2} \dfrac{\partial^2 u}{\partial t^2}.
\end{align*}
Where $c$ is the speed of our wave. Hence Equation \eqref{MaxWave2} predicts the existence of electric waves with a speed:
\begin{align*}
c &= \frac{1}{\sqrt{\mu_0 \varepsilon_0}}.
\end{align*}
If we take the curl of Equation \eqref{curlB}, we get:
\begin{align*}
\nabla \times (\nabla \times \mathbf{B}) &= \nabla \times \left(\mu_0 \varepsilon_0 \dfrac{\partial \mathbf{E}}{\partial t}\right) \\
&= \mu_0 \varepsilon_0 \dfrac{\partial}{\partial t} (\nabla \times \mathbf{E}) \\
&= \mu_0 \varepsilon_0 \dfrac{\partial}{\partial t} \left(-\dfrac{\partial \mathbf{B}}{\partial t}\right) \\
&= -\mu_0 \varepsilon_0 \dfrac{\partial^2 \mathbf{B}}{\partial t^2}.
\end{align*}
Given Equation \eqref{divB} and our later double curl identity, we can replace the left-hand side with $-\Delta \mathbf{B}$:
\begin{align*}
-\Delta \mathbf{B} &= -\mu_0 \varepsilon_0 \dfrac{\partial^2 \mathbf{B}}{\partial t^2} \\
\Delta \mathbf{B} &= \mu_0 \varepsilon_0 \dfrac{\partial^2 \mathbf{B}}{\partial t^2}.
\end{align*}
Hence Maxwell's equations also predict the existence of magnetic waves with a speed $c=\dfrac{1}{\sqrt{\mu_0 \varepsilon_0}}$. Combined this predicts the existence of electromagnetic waves and a formula for calculating their speed, which does indeed yield the speed of light in a vacuum: $c=299,792,458 \mathrm{m}\cdot \mathrm{s}^{-1}$. 