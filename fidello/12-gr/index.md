@def hassim=false;
@def title="General relativity — Fidello"
@def mintoclevel=1

In general relativity, we can use the Einstein-Hilbert action to derive the Einstein field equations (EFEs). The EFEs are a series of partial differential equations that can be used to calculate the components of the metric tensor, $g_{\mu\nu}$. The metric tensor is a type of matrix with sixteen total components that allow us to define proper time in curved spacetime. It has sixteen components because $\mu$ and $\nu$ can take on four different values each, corresponding to the four dimensions of spacetime (e.g. in Cartesian coordinates they are $t$, $x$, $y$ and $z$), so that gives us $4\times 4=16$ combinations of possible $\mu$ and $\nu$ values. Proper time is analogous to distance in spacetime and is the time that passes locally for an observer. 

I should mention, in case you are unfamiliar, that in relativity, the passage of time itself is relative. Objects travelling close to the speed of light or in powerful gravitational fields have time pass substantially slower for them than those at lower velocities and in weaker gravitational fields. 

The Einstein-Hilbert action is:
\begin{align}
S &= \dfrac{c^4}{16\pi G} \int_{\mathbb{R}^4} R \sqrt{\left|\det{g_{\mu\nu}}\right|} d^4 x.
\end{align}
One major difference you may notice between the classical action and the Einstein-Hilbert action is that the classical action is integrated over time whereas the Einstein-Hilbert action is integrated over spacetime (that is what the $d^4x$ and $\mathbb{R}^4$ are about). $R$ is the Ricci scalar which is calculated based on $g_{\mu\nu}$ and $\det{g_{\mu\nu}}$ is the determinant of the metric tensor matrix. The stationary point of this action yields the Einstein Field Equations:
\begin{align*}
G_{\mu\nu} + \Lambda g_{\mu\nu} &= \dfrac{8\pi G}{c^4} T_{\mu\nu}.
\end{align*}
Where $\Lambda$ is the cosmological constant, $G_{\mu\nu}$ is the Einstein tensor which describes spacetime curvature and $T_{\mu\nu}$ is the stress-energy tensor which describes the distribution of mass-energy. This equation relates the curvature of spacetime to the distribution of mass-energy. When you fill in the definition of each of these tensors you end up getting a series of coupled, nonlinear, partial differential equations for the components of the metric tensor. 

These equations are notoriously difficult to solve. Einstein originally thought that, aside from trivial solutions such as the Minkowski metric (which is the metric tensor in empty spacetime in Cartesian coordinates), no exact solution would ever be obtained to his equations. Later in the same year that Einstein published his theory of general relativity, Karl Schwarzchild came up with an exact solution to the field equations for a spherical, non-rotating and non-charged mass. This solution became known as the Schwarzchild metric. That metric is:
\begin{align*}
ds^2 &= \left(1-\dfrac{r_s}{r}\right)c^2 dt^2 - \left(1-\dfrac{r_s}{r}\right)^{-1} dr^2 - r^2 d\theta^2 - r^2 \sin^2{\theta} d\phi^2
\end{align*}
\cite{halstead_2_2021}. Where $r_s$ is the Schwarzchild radius and is defined as:
\begin{align*}
r_s &= \dfrac{2GM}{c^2}.
\end{align*}
It is essentially the radius of the event horizon of a black hole of the object's mass. The metric can also be written in tensor form as:
\begin{align*}
(g_{\mu\nu}) = 
\begin{pmatrix}
1-\dfrac{r_s}{r} & 0 & 0 & 0 \\
0 & -\left(1-\dfrac{r_s}{r}\right)^{-1} & 0 & 0 \\
0 & 0 & -r^2 & 0 \\
0 & 0 & 0 & -r^2 \sin^2{\theta}
\end{pmatrix}
\end{align*}
\cite{halstead_2_2021}.

Another application of action in general relativity is that it can be used to calculate the path an object will take in curved spacetime. As the path the object follows will be the path that maximizes its proper time. The action for this calculation is:

\begin{align}
S &= -mc \int_{\lambda_0}^{\lambda_f} \sqrt{\Big| g_{\mu\nu} \dfrac{dx^{\mu}}{d\lambda} \dfrac{dx^{\nu}}{d\lambda}\Big|}d\lambda.
\end{align}

Why the $-mc$ coefficient? Well, the negative sign is to ensure that minimizing $S$ corresponds to maximizing the proper time. As for the $mc$, it is to get our units right. See the integral itself is in units of metres. $m$ is in units of kilograms and $c$ is in units of metres per second. Consequently our units overall are $\mathrm{kg} \cdot \mathrm{m}^2 \cdot \mathrm{s}^{-1}$. Action is in units of $\mathrm{J}\cdot \mathrm{s}$, where $\mathrm{J}$ denotes Joules, the SI standard unit of energy. Joules are, in turn, defined as $\mathrm{kg}\cdot \mathrm{m}^2 \cdot \mathrm{s}^{-2}$. So $\mathrm{J}\cdot \mathrm{s}$ is $\mathrm{kg}\cdot \mathrm{m}^2 \cdot \mathrm{s}^{-1}$, which matches the units of our $S$. I should also explain that in this integral, $\lambda$ is an arbitrary parameter. Often we choose it to be proper time. Setting $\delta S=0$ yields the geodesic equations which are a series of ordinary differential equations that maximize proper time. 

The geodesic equations are:
\begin{align}
\dfrac{d^2 x^{\mu}}{d\lambda^2} + \Gamma^{\mu}_{\rho \sigma} \dfrac{dx^{\rho}}{d\lambda}\dfrac{dx^{\sigma}}{d\lambda} &=0.
\end{align}
Where $\Gamma^{\mu}_{\rho \sigma}$ are called the Christoffel symbols of the second kind \cite{kay_schaums_1988}{70}. They are defined in terms of the metric tensor as:

\begin{align}
\Gamma^{\mu}_{\rho \sigma} &= \dfrac{1}{2} g^{\mu \nu}\left(\partial_{\nu} g_{\rho \sigma} + \partial_{\rho} g_{\nu \sigma} - \partial_{\sigma} g_{\nu \rho}\right)\label{christdef}
\end{align}
\cite{kay_schaums_1988}{68, 70}. Hence:
\begin{align}
\Gamma^{\mu}_{\rho \sigma} &= \Gamma^{\mu}_{\sigma\rho}.
\end{align}

The non-zero Christoffel symbols for the Schwarzchild metric are:
\begin{align*}
\Gamma^0_{01} &= \dfrac{r_s}{2r(r-r_s)}, \Gamma^1_{00} &&= \dfrac{c^2r_s(r-r_s)}{2r^3}, \Gamma^{1}_{11} &&&= -\dfrac{r_s}{2r(r-r_s)} \\
\Gamma^1_{22} &= r_s - r, \Gamma^1_{33} &&= (r_s-r)\sin^2{\theta}, \Gamma^{2}_{12} &&&= \dfrac{1}{r}\\
\Gamma^2_{33} &= -\dfrac{\sin{2\theta}}{2}, \Gamma^{3}_{13} &&= \dfrac{1}{r}, \Gamma^{3}_{23} &&&= \cot{\theta}
\end{align*}
\cite{mueller_catalogue_2010}{22}. It is important to note that the $x^0$ used here was $t$, not $ct$. I did not bother to manually calculate them because they are quite tedious to calculate and luckily the Schwarzchild metric has been studied enough that it is pretty easy to get the Christoffel symbols from other sources. Hence the geodesic equation for time is:
\begin{align}
\dfrac{d^2 t}{d\lambda^2} + \Gamma^0_{01} \dfrac{dt}{d\lambda} \dfrac{dr}{d\lambda} + \Gamma^0_{10} \dfrac{dt}{d\lambda} \dfrac{dr}{d\lambda} &= 0 \nonumber\\
\dfrac{d^2 t}{d\lambda^2} + 2\Gamma^0_{01} \dfrac{dt}{d\lambda} \dfrac{dr}{d\lambda} &= 0 \nonumber\\
\dfrac{d^2 t}{d\lambda^2} + 2\cdot \dfrac{r_s}{2r(r-r_s)} \dfrac{dt}{d\lambda} \dfrac{dr}{d\lambda} &= 0 \nonumber\\
\dfrac{d^2 t}{d\lambda^2} + \dfrac{r_s}{r(r-r_s)} \dfrac{dt}{d\lambda} \dfrac{dr}{d\lambda} &= 0.\label{tgeod}
\end{align}
As for the $r$ equation:
\begin{align}
\dfrac{d^2 r}{d\lambda^2} + \Gamma^1_{00} \left(\dfrac{dt}{d\lambda}\right)^2 + \Gamma^1_{11}\left(\dfrac{dr}{d\lambda}\right)^2 + \Gamma^1_{22}\left(\dfrac{d\theta}{d\lambda}\right)^2 + \Gamma^1_{33}\left(\dfrac{d\phi}{d\lambda}\right)^2 &= 0 \nonumber \\
\dfrac{d^2 r}{d\lambda^2} + \dfrac{c^2 r_s(r-r_s)}{2r^3}\left(\dfrac{dt}{d\lambda}\right)^2 - \dfrac{r_s}{2r(r-r_s)}\left(\dfrac{dr}{d\lambda}\right)^2 + (r_s-r)\left(\dfrac{d\theta}{d\lambda}\right)^2 + (r_s-r)\sin^2{\theta}\left(\dfrac{d\phi}{d\lambda}\right)^2 &= 0. \label{rgeod}
\end{align}
As for the $\theta$ equation:
\begin{align}
\dfrac{d^2 \theta}{d\lambda^2} + \Gamma^2_{12}\dfrac{dr}{d\lambda}\dfrac{d\theta}{d\lambda} + \Gamma^2_{21}\dfrac{dr}{d\lambda}\dfrac{d\theta}{d\lambda} + \Gamma^2_{33}\left(\dfrac{d\phi}{d\lambda}\right)^2 &= 0 \nonumber \\
\dfrac{d^2 \theta}{d\lambda^2} + 2\Gamma^2_{12}\dfrac{dr}{d\lambda}\dfrac{d\theta}{d\lambda} + \Gamma^2_{33}\left(\dfrac{d\phi}{d\lambda}\right)^2 &= 0 \nonumber \\
\dfrac{d^2 \theta}{d\lambda^2} + \dfrac{2}{r}\dfrac{dr}{d\lambda}\dfrac{d\theta}{d\lambda} - \dfrac{\sin{2\theta}}{2}\left(\dfrac{d\phi}{d\lambda}\right)^2 &= 0. \label{thetageod}
\end{align}
Finally, the $\phi$ equation:
\begin{align}
\dfrac{d^2 \phi}{d\lambda^2} + \Gamma^3_{13}\dfrac{dr}{d\lambda}\dfrac{d\phi}{d\lambda} + \Gamma^3_{31}\dfrac{dr}{d\lambda}\dfrac{d\phi}{d\lambda} + \Gamma^3_{23}\dfrac{d\theta}{d\lambda}\dfrac{d\phi}{d\lambda} + \Gamma^3_{32}\dfrac{d\theta}{d\lambda}\dfrac{d\phi}{d\lambda} &= 0 \nonumber \\
\dfrac{d^2 \phi}{d\lambda^2} + 2\Gamma^3_{13}\dfrac{dr}{d\lambda}\dfrac{d\phi}{d\lambda} + 2\Gamma^3_{23}\dfrac{d\theta}{d\lambda}\dfrac{d\phi}{d\lambda} &= 0 \nonumber \\
\dfrac{d^2 \phi}{d\lambda^2} + \dfrac{2}{r}\dfrac{dr}{d\lambda}\dfrac{d\phi}{d\lambda} + 2\cot{\theta}\dfrac{d\theta}{d\lambda}\dfrac{d\phi}{d\lambda} &= 0. \label{phigeod}
\end{align}

Code Listing \coderef{schwarzschild} contains code for calculating the Schwarzschild geodesic for a hypothetical planet that is far closer to the Sun than Mercury. The animation generated by this code is in Figure \figref{schwarzschildorbit}. I chose such a close orbit because the stronger the gravity, the greater the difference we notice from Newtonian gravity. For instance, in Figure \figref{schwarzschildorbit}, you may notice that our planet's orbit rotates very frequently. 

\codelisting{schwarzschild}{Code for calculating and animating the Schwarzschild geodesic for a hypothetical planet very close to the Sun.}{./code/schwarzschild}{fidello/code/schwarzschild.jl}

\figure{schwarzschildorbit}{right}{600px}{/schwarzschild.gif}{Animation of the Schwarzschild geodesic for a planet very close to the Sun.}