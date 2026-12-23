# Schwarzschild metric
The Schwarzschild metric is:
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
\cite{halstead_2_2021}. The Schwarzschild metric applies to a single, spherical, non-rotating, non-charged mass centred at the origin. It is not a perfect model of any celestial body I am aware of, as some have charge and almost all are rotating and not perfectly spherical. In fact, it is estimated that many supermassive black holes at the centre of galaxies have over a million times more energy stored in their rotation than is released during a supernova explosion. Supernovas usually release on the order of $10^{46}\mathrm{J}$ in energy &mdash; mostly as a burst of neutrinos \cite{yamada_physical_2024} &mdash; whereas Sagittarius A*, the supermassive black hole at the centre of the Milky Way galaxy, is estimated to have over $1\times 10^{53}\mathrm{J}$ stored as rotational energy \cite{daly_new_2024}.

Further, most celestial bodies are within the gravitational field of other bodies. Despite not being a perfect model of any real-world situation, it is a fairly good approximation to many real-world situations. Later we will apply it to modelling the orbital motion of the Earth around the Sun. In this approximation, we calculate a Schwarzschild metric for the Sun and then apply the geodesic equation to predict the motion of the Earth in orbit around it. 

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

Code Listing \coderef{schwarzschild} contains code for calculating the Schwarzschild geodesic for Earth in its orbit around the Sun. The animation generated by this code is in Figure \figref{schwarzschildorbit}.

\codelisting{schwarzschild}{Code for calculating and animating the Schwarzschild geodesic for Earth.}{./code/schwarzschild}{fidello/code/schwarzschild.jl}

\figure{schwarzschildorbit}{right}{600px}{/schwarzschild.gif}{Animation of the Schwarzschild geodesic for Earth.}