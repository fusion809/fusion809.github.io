@def hassim=false;
@def title="Vectors — Prerequisite mathematics — Fidello"
@def mintoclevel=1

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


\toc
\includemd{fidello/02-prereq/i-vector/i-calc.md}
\includemd{fidello/02-prereq/i-vector/ii-diff.md}
\includemd{fidello/02-prereq/i-vector/iii-int.md}
\includemd{fidello/02-prereq/i-vector/iii1-div.md}
\includemd{fidello/02-prereq/i-vector/iii2-stokes.md}
\includemd{fidello/02-prereq/i-vector/iii3-greens.md}
\includemd{fidello/02-prereq/i-vector/iii4-grad.md}

---

← [Matrices](/fidello/02-prereq/h-matrix/) | [Prerequisite mathematics](/fidello/02-prereq/) | [Newton's method](/fidello/02-prereq/j-newton-method/) →
