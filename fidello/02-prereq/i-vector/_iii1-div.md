## Divergence theorem
For instance, the divergence theorem states that:
\begin{align*}
\iiint_V \nabla \cdot \mathbf{F} dV &= \iint_{S} \mathbf{F} \cdot d\mathbf{S}
\end{align*}
\cite{spiegel_schaum_2009}{126}. Where $S$ is the surface of our object, $V$ is the volume of our object and $\mathbf{F}$ is our vector field. It equates the volume integral of the divergence of a vector field to the flux of the field through the boundary of the volume. I should also clarify that $d\mathbf{S}$ is not a matrix, even though I normally reserve bold capital letters for matrices. Instead it is $\hat{\mathbf{n}}dA$, where $\hat{\mathbf{n}}$ is a unit vector perpendicular to the surface and $dA$ refers to that we are integrating over the surface. 

Let us apply this to a sphere centred at the origin with radius 3 and the vector field $\mathbf{F}=(x^2, y^2, z^2)$. Then $\nabla \cdot \mathbf{F} = 2x + 2y + 2z$. We will use spherical coordinates with $x=r\cos{\theta}\sin{\phi}$, $y=r\sin{\theta}\sin{\phi}$ and $z=r\cos{\phi}$. As for $d\mathbf{S}=(\dfrac{\partial \mathbf{r}}{\partial \theta} \times \dfrac{\partial \mathbf{r}}{\partial \phi}) d\theta d\phi$. Hence:
\begin{align*}
\dfrac{\partial \mathbf{r}}{\partial \theta} &= (-r\sin{\theta}\sin{\phi}, r\cos{\theta}\sin{\phi}, 0) \\
\dfrac{\partial \mathbf{r}}{\partial \phi} &= (r\cos{\theta}\cos{\phi}, r\sin{\theta}\cos{\phi}, -r\sin{\phi}) \\
\dfrac{\partial \mathbf{r}}{\partial \theta} \times \dfrac{\partial \mathbf{r}}{\partial \phi} &= \begin{vmatrix}
\hat{\mathbf{i}} & \hat{\mathbf{j}} & \hat{\mathbf{k}} \\
-r\sin{\theta}\sin{\phi} & r\cos{\theta}\sin{\phi} & 0 \\
r\cos{\theta}\cos{\phi} & r\sin{\theta}\cos{\phi} & -r\sin{\phi}
\end{vmatrix} \\
&= \hat{\mathbf{i}} (r\cos{\theta}\sin{\phi}\cdot (-r\sin{\phi}) - 0) - \hat{\mathbf{j}} (-r\sin{\theta}\sin{\phi}\cdot -r\sin{\phi} - 0) + \hat{\mathbf{k}}(-r\sin{\theta}\sin{\phi}\cdot r\sin{\theta}\cos{\phi} - r\cos{\theta}\sin{\phi}\cdot r\cos{\theta}\cos{\phi}) \\
&= -r^2 \cos{\theta}\sin^2{\phi} \hat{\mathbf{i}} + r^2\sin{\theta}\sin^2{\phi}\hat{\mathbf{j}} - r^2\sin{\phi}\cos{\phi}(\sin^2{\theta}+\cos^2{\theta})\hat{\mathbf{k}} \\
&= -r^2 \cos{\theta}\sin^2{\phi} \hat{\mathbf{i}} + r^2\sin{\theta}\sin^2{\phi}\hat{\mathbf{j}} - r^2\sin{\phi}\cos{\phi}\hat{\mathbf{k}} \\
&= r^2(-\cos{\theta}\sin^2{\phi}, \sin{\theta}\sin^2{\phi}, -\sin{\phi}\cos{\phi}) \\
\nabla \cdot \mathbf{F} &= 2x + 2y + 2z \\
dV &= r^2 \sin{\phi}dr d\theta d\phi \\
\mathbf{F} \cdot d\mathbf{S} &= (r^2 \cos^2{\theta}\sin^2{\phi}, r^2\sin^2{\theta}\sin^2{\phi},r^2\cos^2{\phi}) \cdot r^2(-\cos{\theta}\sin^2{\phi}, \sin{\theta}\sin^2{\phi}, -\sin{\phi}\cos{\phi}) d \theta d\phi \\
&= r^4 (\cos^2{\theta}\sin^2{\phi}, \sin^2{\theta}\sin^2{\phi},\cos^2{\phi}) \cdot (-\cos{\theta}\sin^2{\phi}, \sin{\theta}\sin^2{\phi}, -\sin{\phi}\cos{\phi}) d \theta d\phi \\
&= r^4 (-\cos^3{\theta}\sin^4{\phi}+\sin^3{\theta}\sin^4{\phi} - \sin{\phi}\cos^3{\phi})d\theta d\phi.
\end{align*}
Using the identities:
\begin{align*}
\cos^3{\theta} &= \cos^2{\theta}\cos{\theta} \\
&= (1-\sin^2{\theta})\cos{\theta} \\
\sin^3{\theta} &= \sin^2{\theta}\sin{\theta} \\
&= (1-\cos^2{\theta})\sin{\theta} \\
\sin^4{\phi} &= \dfrac{1}{4} (1 - 2 \cos(2 \phi))+\dfrac{1}{8} (1 + \cos(4 \phi)) \\
&= \dfrac{1}{8}(2-4\cos{2\phi}+1+\cos{4\phi}) \\
&= \dfrac{1}{8}(3-4\cos{2\phi}+\cos{4\phi}).
\end{align*}
Hence:
\begin{align*}
r^4 (-\cos^3{\theta}\sin^4{\phi}+\sin^3{\theta}\sin^4{\phi} - \sin{\phi}\cos^3{\phi})d\theta d\phi &= r^4 \left[\dfrac{1}{8}\left((\sin^2{\theta}-1)\cos{\theta} + (1-\cos^2{\theta})\sin{\theta}\right)(3-4\cos{2\phi}+\cos{4\phi})-\sin{\phi}\cos^3{\phi}\right]d\theta d\phi \\
&= 3^4\left[\dfrac{1}{8}\left((\sin^2{\theta}-1)\cos{\theta} + (1-\cos^2{\theta})\sin{\theta}\right)(3-4\cos{2\phi}+\cos{4\phi})-\sin{\phi}\cos^3{\phi}\right]d\theta d\phi \\
&= 81\left[\dfrac{1}{8}\left((\sin^2{\theta}-1)\cos{\theta} + (1-\cos^2{\theta})\sin{\theta}\right)(3-4\cos{2\phi}+\cos{4\phi})-\sin{\phi}\cos^3{\phi}\right]d\theta d\phi.
\end{align*}
Hence our surface integral becomes:
\begin{align*}
\iint_{S} \mathbf{F} \cdot d\mathbf{S} &= \int_{0}^{\pi}\int_0^{2\pi} 81 (-\cos^3{\theta}\sin^4{\phi}+\sin^3{\theta}\sin^4{\phi} - \sin{\phi}\cos^3{\phi})d\theta d\phi \\
&= 81 \left[\dfrac{1}{8}\left((\sin^2{\theta}-1)\cos{\theta} + (1-\cos^2{\theta})\sin{\theta}\right)(3-4\cos{2\phi}+\cos{4\phi})-\sin{\phi}\cos^3{\phi}\right]d\theta d\phi \\
&= \int_0^{\pi} \left[\left(\dfrac{81}{24}\sin^3{\theta} - \dfrac{81}{8}\sin{\theta}-\dfrac{81}{8}\cos{\theta} + \dfrac{81}{24}\cos^3{\theta}\right)(3-4\sin{2\phi}+\cos{4\phi})-81\theta \sin{\phi}\cos^3{\phi}\right]_0^{2\pi} d\phi \\
&= \int_0^{\pi} -81\cdot 2\pi\sin{\phi}\cos^3{\phi} d\phi \\
&= 162\pi \left[\dfrac{\cos^4{\phi}}{4}\right]_0^{\pi} \\
&= \dfrac{81\pi}{2} (\cos^4{\pi}-\cos^4{0}) \\
&= \dfrac{81\pi}{2} (1-1) \\
&= 0.
\end{align*}
The volume integral is:
\begin{align*}
\iiint_V \nabla \cdot \mathbf{F} dV &= \int_0^{\pi} \int_0^{2\pi} \int_0^{3} (2r\cos{\theta}\sin{\phi}+2r\sin{\theta}\sin{\phi}+2r\cos{\phi}) r^2 \sin{\phi} dr d\theta d\phi \\
&= \int_0^{\pi} \int_0^{2\pi} \int_0^{3} 2r^3(\cos{\theta}\sin^2{\phi}+\sin{\theta}\sin^2{\phi}+\cos{\phi}\sin{\phi}) dr d\theta d\phi \\
&= \int_0^{\pi} \int_0^{2\pi} \left[\dfrac{2r^4}{4}\right]_0^3 (\cos{\theta}\sin^2{\phi}+\sin{\theta}\sin^2{\phi}+\cos{\phi}\sin{\phi}) d\theta d\phi \\
&= \int_0^{\pi} \int_0^{2\pi} \left[\dfrac{81}{2}\right] (\cos{\theta}\sin^2{\phi}+\sin{\theta}\sin^2{\phi}+\cos{\phi}\sin{\phi}) d\theta d\phi \\
&= \dfrac{81}{2} \int_0^{\pi} \int_0^{2\pi} (\cos{\theta}\sin^2{\phi}+\sin{\theta}\sin^2{\phi}+\cos{\phi}\sin{\phi}) d\theta d\phi \\
&= \dfrac{81}{2} \int_0^{\pi} \left[\sin{\theta}\sin^2{\phi} - \cos{\theta}\sin^2{\phi} + \theta \cos{\phi}\sin{\phi}\right]_0^{2\pi} d\phi \\
&= \dfrac{81}{2} \int_0^{\pi} 2\pi \cos{\phi}\sin{\phi}d\phi \\
&= \dfrac{81\pi}{2} \int_0^{\pi} \sin{2\phi} d\phi \\
&= \dfrac{81}{2} \left[-\dfrac{\cos{2\phi}}{2}\right]_0^{\pi} \\
&= 0.
\end{align*}
Hence the surface and volume integrals are equal as we would expect given the divergence theorem. 