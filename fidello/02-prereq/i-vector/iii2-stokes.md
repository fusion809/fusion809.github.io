#### Stokes' theorem
Stokes' theorem states that \cite{spiegel_schaum_2009}{126}:
\begin{align*}
\iint_S (\nabla \times \mathbf{F}) \cdot d\mathbf{S} &= \oint_C \mathbf{F} \cdot d\mathbf{r}.
\end{align*}
Where $S$ is a surface and $C$ is a boundary curve oriented counterclockwise. The vector $d\mathbf{S}$ is perpendicular to the surface and points outward. 

\figure{stokesparabolas}{right}{600px}{/fidello/svg/stokes-theorem-parabolas-shaded.svg}{Region (in purple) we are integrating over to test out Stokes' theorem.}
Say we wanted to integrate $\mathbf{F}=x^2 \hat{\mathbf{i}} + y^2 \hat{\mathbf{j}} - z^2 \hat{\mathbf{k}}$ and our surface is in the $xy$ plane so $d\mathbf{S}=\hat{\mathbf{k}}dxdy$. The precise part of the $xy$ plane we will integrate over is bounded, on top, by $y=8-x^2$ and on the bottom by $y=x^2$ for $x\in[-2,2]$. Hence our surface integral is:
\begin{align*}
\int_{-2}^2 \int_{x^2}^{8-x^2} \nabla \times (x^2, y^2, -z^2) \cdot (0, 0, 1) dx dy.
\end{align*}
Let us work on the curl:
\begin{align*}
\nabla \times (x^2, y^2, -z^2) &= \begin{vmatrix}
\hat{\mathbf{i}} & \hat{\mathbf{j}} & \hat{\mathbf{k}} \\
\dfrac{\partial}{\partial x} & \dfrac{\partial}{\partial y} & \dfrac{\partial}{\partial z} \\
x^2 & y^2 & -z^2
\end{vmatrix} \\
&= \hat{\mathbf{i}} \left(\dfrac{\partial}{\partial y} (-z^2) - \dfrac{\partial}{\partial z} (y^2)\right) - \hat{\mathbf{j}} \left(\dfrac{\partial}{\partial x} (-z^2) - \dfrac{\partial}{\partial z} (x^2)\right) + \hat{\mathbf{k}} \left(\dfrac{\partial}{\partial x} (y^2) - \dfrac{\partial}{\partial y} (x^2)\right) \\
&= (0, 0, 0). 
\end{align*}
Hence our surface integral is just zero. As for the contour integral:
\begin{align*}
\oint_C \mathbf{F} \cdot d\mathbf{r} &= \oint_C (x^2, y^2, -z^2) \cdot (dx, dy, dz) \\
&= \oint_C x^2 dx + y^2 dy - z^2 dz \\
&= \oint_C x^2 dx + y^2 dy.
\end{align*}
The $z^2dz$ term is just zero because we are in the $xy$ plane. We will calculate our integral along each section of our curve. For the upper section defined by $y=8-x^2$, we have $dy=-2xdx$ and $x\in[-2, 2]$. It is important to note that while contour integrating, we need to pay attention to the order of our bounds as we need to orient them so that our integration goes counterclockwise. For the upper part of our curve, we will be going from right to left so we will integrate from $x=2$ to $x=-2$.
\begin{align*}
I_1 &= \int_{2}^{-2} x^2 + (8-x^2)^2 \cdot -2xdx \\
&= \int_{2}^{-2} x^2 + (64-16x^2+x^4) \cdot -2x dx \\
&= \int_{2}^{-2} x^2 - 128x + 32x^3 - 2x^5 dx \\
&= \left[\dfrac{x^3}{3} - 64x^2 + 8x^4 - \dfrac{x^6}{3}\right]_{2}^{-2} \\
&= -\dfrac{8}{3} - 64(4) + 8(16) - \dfrac{64}{3}  - \left(\dfrac{8}{3} - 64(4) + 8(16) - \dfrac{64}{3}\right) \\
&= -\dfrac{16}{3}.
\end{align*}
As for the bottom curve, $y=x^2$ and $dy=2xdx$ and we will go from left to right:
\begin{align*}
I_2 &= \int_{-2}^2 x^2 + (x^2)^2 \cdot 2x dx \\
&= \int_{-2}^2 x^2 + x^4 \cdot 2x dx \\
&= \int_{-2}^2 x^2 + 2x^5 dx \\
&= \left[\dfrac{x^3}{3} + \dfrac{x^6}{3}\right]_{-2}^2 \\
&= \dfrac{8}{3} + \dfrac{64}{3} - \left(-\dfrac{8}{3} - \dfrac{64}{3}\right) \\
&= \dfrac{16}{3}.
\end{align*}
Hence our contour integral becomes:
\begin{align*}
\oint_C x^2 dx + y^2 dy &= I_1 + I_2 \\
&= -\dfrac{16}{3} + \dfrac{16}{3} \\
&= 0.
\end{align*}
Hence we find that Stokes' theorem matches what we get from manually calculating both integrals.