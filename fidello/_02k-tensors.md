## Tensors
As previously said, tensors generalize matrices to higher dimensions. Scalars are rank-zero tensors; vectors are rank-one tensors; matrices are rank-two tensors; and so on. Typically they are represented with subscripts and/or superscripts. The number of subscripts/superscripts is equal to the rank of the tensor. For instance, one of the most important tensors in physics and differential geometry is the metric tensor, $g_{ab}$. As you can see, it is a rank-two tensor, that is, a matrix. It helps us specify distance in different coordinate systems and geometries. We typically use $x^a$ to denote our position vector. Specifically, if we wish to calculate an infinitesimal distance $ds$:
\begin{align*}
ds^2 &= \sum_{a} \sum_{b} g_{ab} dx^a dx^b \\
&= g_{11} dx^1 dx^1 + g_{12} dx^1 dx^2 + g_{13} dx^1 dx^3 + g_{21} dx^2 dx^1 + g_{22} dx^2 dx^2 + g_{23} dx^2 dx^3 + g_{31} dx^3 dx^1 + g_{32} dx^3 dx^2 + g_{33} dx^3 dx^3
\end{align*}
Where $dx^a$ is the corresponding infinitesimal displacement along the $a$th coordinate. This can be expressed more compactly using Einstein summation notation as:
\begin{align*}
ds^2 &= g_{ab} dx^a dx^b.
\end{align*}
In the Einstein summation notation, if we have an index appear in a subscript as well as a superscript within the same term, we sum over that index. Sometimes this notation is instead defined as whenever we have a repeated index (regardless of whether it is in the subscript or superscript), we sum over that index. We will sometimes use this definition to show the utility of the summation convention.

In the above equation, because $a$ and $b$ appear in both a subscript and superscript, we sum over both of them. When we are in the Cartesian coordinate system with a perfectly flat geometry, the metric tensor is actually the identity matrix. Hence:
\begin{align*}
ds^2 &= 1 dx^1 dx^1 + 0 dx^1 dx^2 + 0 dx^1 dx^3 + 0 dx^2 dx^1 + 1 dx^2 dx^2 + 0 dx^2 dx^3 + 0 dx^3 dx^1 + 0 dx^3 dx^2 + 1 dx^3 dx^3 \\
&= dx^2 + dy^2 + dz^2.
\end{align*}
As $dx^1=dx$, $dx^2=dy$ and $dx^3=dz$. In the last line the superscripts represent powers. We can see that this is essentially just the Pythagorean theorem.

This concept of distance is extended in relativity to provide a measure of distance in spacetime, which is also known as proper time. In relativity, we usually use Greek letters for subscripts and superscripts when they include elements for both space and time though.
For polar coordinates, we use the metric tensor:
\begin{align*}
(g_{ab}) &= \begin{bmatrix}
1 & 0 \\
0 & r^2
\end{bmatrix}.
\end{align*}
Hence:
\begin{align*}
ds^2 = dr^2 + r^2 d\theta^2.
\end{align*}
Dividing by $dt^2$, we get:
\begin{align*}
\left(\dfrac{ds}{dt}\right)^2 &= \left(\dfrac{dr}{dt}\right)^2 + r^2 \left(\dfrac{d\theta}{dt}\right)^2.
\end{align*}
$\dfrac{ds}{dt}$ is velocity, hence:
\begin{align*}
v^2 &= \dot{r}^2 + r^2 \dot{\theta}^2.
\end{align*}
We will derive this relationship when we analyse the motion of pendulums. How do we calculate the metric tensor? Well, if $x^a$ denote the Cartesian coordinates and $y^a$ denotes the set of coordinates your metric tensor pertains to. Then we calculate the Jacobian matrix where $\mathbf{f}=\mathbf{x}$ and the variables we differentiate $\mathbf{f}$'s components with respect to are $y^a$. That is:
\begin{align*}
J_{ab} &= \dfrac{\partial x^a}{\partial y^b}.\\
\mathbf{J}^T &= (J_{ba})
\end{align*}
Then we can define $g_{ab}$ as:
\begin{align*}
(g_{ab}) &= \mathbf{J}^T \mathbf{J} \\
g_{ab} &= \sum_{c} \dfrac{\partial x^c}{\partial y^a} \dfrac{\partial x^c}{\partial y^b} \\
&= \dfrac{\partial x^c}{\partial y^a} \dfrac{\partial x^c}{\partial y^b}.
\end{align*}
Hence the metric tensor is symmetric. That is $g_{ab}=g_{ba}$.

The Einstein summation notation can be used to more succinctly write the matrix product and dot product, if we add over repeated indices regardless of whether they are in subscripts or superscripts. Say we have two matrices $\mathbf{A}=(A_{ij})$ and $\mathbf{B}=(B_{jk})$, then the matrix product is:
\begin{align*}
\mathbf{A}\mathbf{B} &= (A_{ij} B_{jk}).
\end{align*}
As for dot product, say we have $\mathbf{u}=(u_i)$ and $\mathbf{v}=(v_i)$ then:
\begin{align*}
\mathbf{u}\cdot\mathbf{v} &= u_i v_i.
\end{align*}
You may be wondering whether the position of indices (whether they are subscripts or superscripts) is arbitrary. It is not. For the metric tensor $g_{ab}$, to raise the indices we need to invert the matrix. Hence for polar coordinates:
\begin{align*}
(g^{ab}) &= \begin{bmatrix}
1 & 0 \\
0 & \dfrac{1}{r^2}
\end{bmatrix}.
\end{align*}
For other tensors, we can raise subscript using the inverted metric tensor and lower it using the metric tensor itself. For example:
\begin{align*}
g^{ab} u_b &= u^a \\
g_{ab} x^a &= x_b.
\end{align*}
Due to the fact that $g^{ab}$ is the inverse of $g_{ab}$ we have:
\begin{align*}
g_{ab} g^{bc} &= \delta_a^c.
\end{align*}
Where ${\delta}_a^c$ is the Kronecker delta. It is equal to one if the indices match and zero otehrwise and hence the matrix formed by the elements of $\delta_a^c$ is the identity matrix.
Further, $\dfrac{\partial f}{\partial x^a}=\partial_a f$ and makes up the components of $\nabla f$.  
