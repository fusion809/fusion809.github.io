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
\int\int \int_V \nabla \cdot \mathbf{F} dV &= \int\int_{S} \mathbf{F} \cdot d\mathbf{S}.
\end{align*}
Is known as the divergence theorem. Where $S$ is the surface of our object, $V$ is the volume of our object and $\mathbf{F}$ is our vector field. It equates the volume integral of the divergence of a vector field to the flux of the field through the boundary of the volume. 

The stokes theorem states that:
\begin{align*}
\int\int_S (\nabla \times \mathbf{F}) \cdot d\mathbf{S} &= \oint_C \mathbf{F} \cdot d\mathbf{r}.
\end{align*}
Where $S$ is a surface and $C$ is its boundary. 