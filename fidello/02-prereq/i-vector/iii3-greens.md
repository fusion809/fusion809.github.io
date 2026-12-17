#### Green's theorem
Green's theorem states that \cite{spiegel_schaum_2009}{127}:
\begin{align*}
\oint_C Pdx + Qdy = \iint_R \left(\dfrac{\partial Q}{\partial x} - \dfrac{\partial P}{\partial y}\right)dA.
\end{align*}
Where $R$ is the region in the $xy$-plane that is enclosed by the curve $C$. $C$ is oriented counterclockwise.

Say we wanted to integrate $P=x^3$ and $Q=y^2$ around a single in the $xy$ plane that is centred at the origin with radius 3. Then $x=3\cos{t}$, $dx=-3\sin{t} dt$, $y=3\sin{t}$ and $dy=3\cos{t}dt$ and $t\in [0,2\pi]$. Then:
\begin{align*}
\oint_C Pdx + Qdy &= \int_0^{2\pi} (3\cos{t})^3 \cdot -3\sin{t} dt + (3\sin{t})^2 \cdot 3\cos{t} dt \\
&= \int_0^{2\pi} -81\cos^3{t}\sin{t} + 27\sin^2{t}\cos{t} dt.
\end{align*}
Via integration by substitution we obtain:
\begin{align*}
\oint_C Pdx + Qdy &= \left[\dfrac{81}{4} \cos^4{t} + \dfrac{27}{3}\sin^3{t}\right]_0^{2\pi} \\
&= 0.
\end{align*}
The area integral we would instead tackle using polar coordinates. $dA=rdrd\theta$. $\dfrac{\partial Q}{\partial x}=0$ and $\dfrac{\partial P}{\partial y} = 0$. $x=r\cos{\theta}$ and $y=r\sin{\theta}$:
\begin{align*}
\iint_R \left(\dfrac{\partial Q}{\partial x} - \dfrac{\partial P}{\partial y}\right)dA &= \int_0^{2\pi} \int_{0}^3 \left(0 - 0\right) rdrd\theta \\
&= 0.
\end{align*}
Hence we find that Green's theorem matches what we get from manually calculating both integrals.