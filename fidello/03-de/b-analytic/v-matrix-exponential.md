### Assuming an exponential solution in matrix form
We can write a homogeneous linear ODE with constant coefficients in matrix form as a system of first-order homogeneous ODEs with constant coefficients and then place them within matrices. Specifically, we can write them in the form:
\begin{align*}
\mathbf{y}' &= \mathbf{A}\mathbf{y}.
\end{align*}
Say, for example, we had the ODE $y''+3y'+y=0$. Then we could define $u=y'$ and rewrite our second-order ODE as:
\begin{align*}
y' &= u \\
u' &= -3u - y.
\end{align*}
Or, in matrix form:
\begin{align*}
\begin{bmatrix}
y' \\
u'
\end{bmatrix} &= \begin{bmatrix}
0 & 1 \\
-1 & -3
\end{bmatrix} \begin{bmatrix}
y \\
u
\end{bmatrix}.
\end{align*}
How do we solve this system? Well, we find the eigenvalues and eigenvectors of our square matrix of coefficients, $\mathbf{A}$. First, to find the eigenvalues we will solve:
\begin{align*}
\det(\mathbf{A}-\lambda \mathbf{I}) &= 0 \\
\begin{vmatrix}
-\lambda & 1 \\
-1 & -3-\lambda
\end{vmatrix} &= 0 \\ 
0 &= -\lambda (-3-\lambda) - 1 \times -1 \\
0 &= 3\lambda + \lambda^2 + 1 \\
0 &= \lambda^2 + 3\lambda + 1 \\
\lambda &= \dfrac{-3\pm \sqrt{3^2-4\times 1 \times 1}}{2\times 1} \\
&= \dfrac{-3\pm \sqrt{9-4}}{2} \\
&= \dfrac{-3\pm \sqrt{5}}{2}.
\end{align*}
As for the eigenvectors, we obtain them by solving $(\mathbf{A}-\lambda \mathbf{I})\mathbf{y} =0$. Let the first element of the eigenvectors be 1:
\begin{align*}
\begin{bmatrix}
-\dfrac{-3\pm \sqrt{5}}{2} & 1 \\
-1 & -3-\dfrac{-3\pm \sqrt{5}}{2}
\end{bmatrix} \begin{bmatrix}
1 \\
z
\end{bmatrix} &= \begin{bmatrix}
0 \\
0
\end{bmatrix}.
\end{align*}
We will focus on the first line, as remember the matrix is rank deficient, which means that these equations will both give us the same information:
\begin{align*}
-\dfrac{-3\pm \sqrt{5}}{2} + z &= 0 \\
z &= \dfrac{-3\pm \sqrt{5}}{2}.
\end{align*}
Hence our eigenvectors are:
\begin{align*}
\mathbf{v} &= \begin{bmatrix}
1 \\
\dfrac{-3\pm \sqrt{5}}{2}
\end{bmatrix}.
\end{align*}

This means that our solution is of the form:
\begin{align*}
\mathbf{y} &= c_1 \mathbf{v}_1 e^{\lambda_1 x} + c_2 \mathbf{v}_2 e^{\lambda_2 x} \\
&= c_1 \begin{bmatrix}
1 \\
\dfrac{-3+ \sqrt{5}}{2}
\end{bmatrix} e^{\left(\frac{-3+ \sqrt{5}}{2}\right)x} + c_2 \begin{bmatrix}
1 \\
\dfrac{-3- \sqrt{5}}{2}
\end{bmatrix} e^{\left(\frac{-3- \sqrt{5}}{2}\right)x}.
\end{align*}
In other words:
\begin{align*}
y &= c_1 e^{\left(\frac{-3+ \sqrt{5}}{2}\right)x} + c_2 e^{\left(\frac{-3- \sqrt{5}}{2}\right)x} \\
u &= \frac{-3+ \sqrt{5}}{2} c_1 e^{\left(\frac{-3+ \sqrt{5}}{2}\right)x} + \frac{-3- \sqrt{5}}{2} c_2 e^{\left(\frac{-3- \sqrt{5}}{2}\right)x}.
\end{align*}