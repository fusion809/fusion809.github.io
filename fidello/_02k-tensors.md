## Tensors
As previously said, tensors generalize matrices to higher dimensions. Scalars are rank-zero tensors; vectors are rank-one tensors; and matrices are rank-two tensors. That being said, rank-three and above tensors do also exist. Typically, tensors are represented by Latin letters with subscripts and/or superscripts. The total number of subscripts/superscripts is equal to the rank of the tensor.

### Introduction to the metric tensor
One of the most important tensors in relativity and differential geometry is the metric tensor, $g_{ab}$. As you can see by its number of indices, it is a rank-two tensor, that is, a matrix. It helps us specify distance in different coordinate systems and geometries. We typically use $x^a$ to denote our position vector and hence $dx^a$ to denote an infinitesimal change in position. Specifically, if we wish to calculate the infinitesimal displacement $ds$ that corresponds to this displacement:
\begin{align*}
ds^2 &= \sum_{a} \sum_{b} g_{ab} dx^a dx^b \\
&= g_{11} dx^1 dx^1 + g_{12} dx^1 dx^2 + g_{13} dx^1 dx^3 + g_{21} dx^2 dx^1 + g_{22} dx^2 dx^2 + g_{23} dx^2 dx^3 + g_{31} dx^3 dx^1 + g_{32} dx^3 dx^2 + g_{33} dx^3 dx^3
\end{align*}
This can be expressed more compactly using Einstein summation notation as:
\begin{align*}
ds^2 &= g_{ab} dx^a dx^b.
\end{align*}
In the Einstein summation notation (or convention), repeated indices are summed over \cite{kay_schaums_1988}{1}. So in the above $ds^2$ equation both $a$ and $b$ appear twice in the term $g_{ab} dx^a dx^b$, so we sum over $a$ and $b$. 

In the above equation, because $a$ and $b$ appear in both a subscript and superscript, we sum over both of them. When we are in the Cartesian coordinate system with a perfectly flat geometry, the metric tensor is actually the identity matrix. Hence:
\begin{align*}
ds^2 &= 1 dx^1 dx^1 + 0 dx^1 dx^2 + 0 dx^1 dx^3 + 0 dx^2 dx^1 + 1 dx^2 dx^2 + 0 dx^2 dx^3 + 0 dx^3 dx^1 + 0 dx^3 dx^2 + 1 dx^3 dx^3 \\
&= dx^2 + dy^2 + dz^2.
\end{align*}
As $dx^1=dx$, $dx^2=dy$ and $dx^3=dz$. In the last line the superscripts represent powers. We can see that this is essentially just the Pythagorean theorem.

This concept of distance is extended in Einstein's theories of special and general relativity to provide a measure of distance in spacetime, which is also known as proper time. In relativity, we usually use Greek letters for subscripts and superscripts when they include elements for both space and time though. Specifically the letters $\mu$ and $\nu$ are popular for these indices, although $\alpha$, $\beta$ and $\gamma$ are sometimes also used. 

### Example: polar coordinates metric tensor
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
We will derive this relationship when we analyse the motion of pendulums. 

### Calculating the metric tensor
How do we calculate the metric tensor? Well, if $x^a$ denotes the Cartesian coordinates and $y^a$ denotes the set of coordinates your metric tensor pertains to. Then we calculate the Jacobian matrix where $\mathbf{f}=\mathbf{x}$ and the variables we differentiate $\mathbf{f}$'s components with respect to are $y^a$. That is:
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

### Applications of Einstein summation notation
The Einstein summation notation can be used to more succinctly write the matrix product and dot product, if we add over repeated indices regardless of whether they are in subscripts or superscripts. Say we have two matrices $\mathbf{A}=(A_{ij})$ and $\mathbf{B}=(B_{jk})$, then the matrix product is:
\begin{align*}
\mathbf{A}\mathbf{B} &= (A_{ij} B_{jk}).
\end{align*}
As for dot product, say we have $\mathbf{u}=(u_i)$ and $\mathbf{v}=(v_i)$ then:
\begin{align*}
\mathbf{u}\cdot\mathbf{v} &= u_i v_i.
\end{align*}

### Positioning of indices
You may be wondering whether the position of indices (whether they are subscripts or superscripts) is arbitrary. It is not. This brings us to a major strength of tensors, which is that they are easy to transform to new coordinate systems. Subscripts denote covariant components whereas superscripts denote contravariant components. This distinction is relevant when it comes to changing coordinate systems. If we have any tensor from the $y^a$ coordinate system with with can transform its covariant components like this \cite{kay_schaums_1988}{29}:
\begin{align*}
\bar{T}_c &= T_a \dfrac{\partial y^a}{\partial \bar{y}^c}.
\end{align*}
Likewise if the contravariant components can be transformed like this \cite{kay_schaums_1988}{29}:
\begin{align*}
\bar{T}^c &= T^a \dfrac{\partial \bar{y}^a}{\partial y^c}.
\end{align*}
You probably have noticed that we are essentially just multiplying by the Jacobian matrix of the transformation for the covariant components. As for the contravariant components, we are multiplying by the Jacobian of the inverse transformation (the Jacobian we would get if we were changing from $\bar{y}^a$ to $y^a$ coordinates).

For the metric tensor $g_{ab}$, to convert the components from covariant to contravariant, we need to invert the matrix. Hence for polar coordinates:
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
Where ${\delta}_a^c$ is the Kronecker delta. It is equal to one if the indices match and zero otherwise and hence the matrix formed by the elements of $\delta_a^c$ is the identity matrix.
Further, $\dfrac{\partial f}{\partial x^a}=\partial_a f$ and makes up the components of $\nabla f$.  
