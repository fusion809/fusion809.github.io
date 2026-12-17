## Vectors
Vectors can be thought of as arrows in space. They have $n$ components in $n$-dimensional space. So a vector in three-dimensional space will have three components. Vectors have two important qualities: direction and length. If you have a vector $\mathbf{v}$, its magnitude (or length) is denoted as $|\mathbf{v}|$ and is calculated by squaring each component of the vector, adding these squared components together, and taking the square root of the result. This is a result of the Pythagorean theorem. 

Say we have a vector $\mathbf{v}=(1,1,1)$. This means it has length $1$ along the $x$ axis, $1$ along the $y$ axis and $1$ along the $z$ axis. So its overall length is $|\mathbf{v}|=\sqrt{1^2+1^2+1^2}=\sqrt{3}$. The positive signs indicate that it is pointing in the positive $x$, $y$ and $z$ directions, too. We can also write this vector as $\mathbf{v}=1\hat{\mathbf{i}}+1\hat{\mathbf{j}}+1\hat{\mathbf{k}}$, where $\hat{\mathbf{i}}$, $\hat{\mathbf{j}}$ and $\hat{\mathbf{k}}$ are the unit vectors in the $x$, $y$ and $z$ directions, respectively. They are unit vectors because they are of length $1$. 

This means that:
\begin{align*}
\hat{\mathbf{i}} &= (1,0,0)\\
\hat{\mathbf{j}} &= (0,1,0)\\
\hat{\mathbf{k}} &= (0,0,1).
\end{align*}

Like with other matrices, we can add and subtract vectors by simply adding and subtracting their elements. We can also multiply a vector by a scalar, which means multiplying each element of the vector by the scalar. There are also two kinds of product we can define between vectors. 

The first is the dot product and the second is the cross product. The dot product, which is also known as the scalar or inner product, takes two vectors and returns a scalar. For two vectors $\mathbf{a}=(a_1,a_2,a_3,\dots,a_n)$ and $\mathbf{b}=(b_1,b_2,b_3,\dots,b_n)$, the dot product is defined as:
\begin{align*}
\mathbf{a}\cdot\mathbf{b} &= a_1b_1 + a_2b_2 + a_3b_3 + \dots + a_nb_n.
\end{align*}
There is a geometric way of thinking of $\mathbf{a}\cdot \mathbf{b}$. It is equal to the product of the magnitudes of the two vectors multiplied by cosine of the angle between them. That is:
\begin{align*}
\mathbf{a} \cdot \mathbf{b} &= |\mathbf{a}||\mathbf{b}|\cos\theta.
\end{align*}
Where $\theta$ is the angle between $\mathbf{a}$ and $\mathbf{b}$. If the two vectors are perpendicular, in other words orthogonal, then $\theta=90^{\circ}$ and $\cos{\theta}=0$. Hence their dot product will be zero. Another important quality of the dot product is that it is commutative, which means the order in which two vectors are dotted does not matter. 

As for the cross product, for two three dimensional vectors it is defined as:
\begin{align*}
\mathbf{a} \times \mathbf{b} &= \begin{vmatrix}
\hat{\mathbf{i}} & \hat{\mathbf{j}} & \hat{\mathbf{k}} \\
a_1 & a_2 & a_3 \\
b_1 & b_2 & b_3
\end{vmatrix} \\
&= \begin{vmatrix}
a_2 & a_3 \\
b_2 & b_3
\end{vmatrix} \hat{\mathbf{i}} - \begin{vmatrix}
a_1 & a_3 \\
b_1 & b_3
\end{vmatrix} \hat{\mathbf{j}} + \begin{vmatrix}
a_1 & a_2 \\
b_1 & b_2
\end{vmatrix} \hat{\mathbf{k}} \\
&= (a_2b_3 - a_3b_2)\hat{\mathbf{i}} - (a_1b_3 - a_3b_1)\hat{\mathbf{j}} + (a_1b_2 - a_2b_1)\hat{\mathbf{k}}.
\end{align*}
It produces a vector that is perpendicular to both $\mathbf{a}$ and $\mathbf{b}$ and has length $|\mathbf{a}||\mathbf{b}|\sin{\theta}$ where $\theta$ is the angle between $\mathbf{a}$ and $\mathbf{b}$. The cross product is also anti-commutative, which means that $\mathbf{a} \times \mathbf{b} = -\mathbf{b} \times \mathbf{a}$.

### Vector calculus
It is important to note that vectors can have functions for their components. Consequently, concepts we know from calculus can be applied to vectors. We can also construct vectors using scalar functions and a vector operator known as the gradient operator. It is denoted as $\nabla$ and it is defined as:
\begin{align*}
\nabla &= \left(\dfrac{\partial}{\partial x}, \dfrac{\partial}{\partial y}, \dfrac{\partial}{\partial z}\right).
\end{align*}
If we apply this operator to a function, say $f(x,y,z)$ we get:
\begin{align*}
\nabla f &= \left(\dfrac{\partial f}{\partial x}, \dfrac{\partial f}{\partial y}, \dfrac{\partial f}{\partial z}\right).
\end{align*}
This is a vector in the direction that $f$ increases most rapidly. The magnitude of this vector is the rate of change of $f$ in that direction. It is called the gradient of $f$.

If we have a vector $\mathbf{v}$, we can calculate its divergence and curl and denote it using $\nabla$. Specifically the divergence is:
\begin{align*}
\nabla \cdot \mathbf{v} &= \dfrac{\partial v_1}{\partial x} + \dfrac{\partial v_2}{\partial y} + \dfrac{\partial v_3}{\partial z}.
\end{align*}
As its name suggests, it is a measure of how much the vector field is diverging or converging at each point.

Its curl is defined as:
\begin{align*}
\nabla \times \mathbf{v} &= \begin{vmatrix}
\hat{\mathbf{i}} & \hat{\mathbf{j}} & \hat{\mathbf{k}} \\
\frac{\partial}{\partial x} & \frac{\partial}{\partial y} & \frac{\partial}{\partial z} \\
v_1 & v_2 & v_3
\end{vmatrix}.
\end{align*}
As the name suggests the curl of a vector field is a measure of its rotational tendency.

$\Delta$ is an operator known as the Laplacian. It is defined as:
\begin{align*}
\Delta &= \nabla \cdot \nabla\\
&= \left(\dfrac{\partial}{\partial x}, \dfrac{\partial}{\partial y}, \dfrac{\partial}{\partial z}\right) \cdot \left(\dfrac{\partial}{\partial x}, \dfrac{\partial}{\partial y}, \dfrac{\partial}{\partial z}\right) \\
&= \dfrac{\partial^2}{\partial x^2} + \dfrac{\partial^2}{\partial y^2} + \dfrac{\partial^2}{\partial z^2}.
\end{align*}
Directional derivatives give us the gradient of our function in a specified direction. We specify the direction using a unit vector (vector of length 1) $\hat{\mathbf{u}}$. Then the directional derivative in $\hat{\mathbf{u}}$'s direction is:
\begin{align*}
\nabla_{\hat{\mathbf{u}}} f &= \hat{\mathbf{u}} \cdot \nabla f.
\end{align*}

#### Integral theorems
There are several theorems involving integrals of vector quantities and vector products. For instance:
\begin{align*}
\iiint_V \nabla \cdot \mathbf{F} dV &= \iint_{S} \mathbf{F} \cdot d\mathbf{S}.
\end{align*}
Is known as the divergence theorem. Where $S$ is the surface of our object, $V$ is the volume of our object and $\mathbf{F}$ is our vector field. It equates the volume integral of the divergence of a vector field to the flux of the field through the boundary of the volume. 

Let us apply this to a sphere centred at the origin with radius 3 and the vector field $\mathbf{F}=(x^2, y^2, z^2)$. Then $\nabla \cdot \mathbf{F} = 2x + 2y - xy\sin{z}$. We will use spherical coordinates with $x=r\cos{\theta}\sin{\phi}$, $y=r\sin{\theta}\sin{\phi}$ and $z=r\cos{\phi}$. As for $d\mathbf{S}=(\dfrac{\partial \mathbf{r}}{\partial \theta} \times \dfrac{\partial \mathbf{r}}{\partial \phi}) d\theta d\phi$. Hence:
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
Stokes' theorem states that:
\begin{align*}
\iint_S (\nabla \times \mathbf{F}) \cdot d\mathbf{S} &= \oint_C \mathbf{F} \cdot d\mathbf{r}.
\end{align*}
Where $S$ is a surface and $C$ is a boundary curve oriented counterclockwise. The vector $d\mathbf{S}$ is perpendicular to the surface and points outward. 

\figure{stokesparabolas}{right}{600px}{/fidello/svg/stokes-theorem-parabolas.svg}{Region we are integrating over to test out Stokes' theorem.}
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

Green's theorem states that:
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

The gradient theorem states that:
\begin{align*}
\int_C \nabla f \cdot d\mathbf{r} &= f(\mathbf{r}_2) - f(\mathbf{r}_1).
\end{align*}
Where $\mathbf{r}_1$ is the starting point of the curve and $\mathbf{r}_2$ is the end point of the curve. This is essentially the line integral equivalent of the fundamental theorem of calculus.