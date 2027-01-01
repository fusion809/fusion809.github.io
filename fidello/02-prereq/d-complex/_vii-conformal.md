# Conformal mapping
An analytical function $f(z)=u(x,y)+iv(x,y)$ that is nonzero in some region $\mathcal{R}$ maps this region from the complex plane ($xy$ plane) to the $uv$ plane in a process called conformal mapping \cite{spiegel_schaum_2009a}{243}. This mapping will preserve any angles in $\mathcal{R}$ and reproduce them in both magnitude and sense in the $uv$ plane. The determinant of the Jacobian for this transformation is given by $|f'(z)|$. The full Jacobian is:
\begin{align*}
\mathbf{J} &= \begin{bmatrix}
\dfrac{\partial u}{\partial x} & \dfrac{\partial u}{\partial y} \\
\dfrac{\partial v}{\partial x} & \dfrac{\partial v}{\partial y}
\end{bmatrix}
\end{align*}
\cite{spiegel_schaum_2009a}{242}. An example of a conformal map is if you have a unit circle in the complex plane as your $\mathcal{R}$ and you apply the mapping $f(z)=\dfrac{1}{z}$ it actually inverts the selection. So instead of your region being the unit circle, your region in the $uv$ plane ends up being everything outside the unit circle \cite{spiegel_schaum_2009a}{253}.

One major reason I have added so much content on complex analysis to this article is that, interestingly, conformal mapping is actually used in string theory. In string theory, the worldsheet swept out by the string is a 2-dimensional surface and we can treat the two dimensions of this surface $\tau$ and $\sigma$ as the real and imaginary parts of a complex number \cite{mcmahon_string_2008}{94}. The worldsheet is essentially the path through spacetime that the string travels along. For a point particle, we would instead describe its path in spacetime as a worldline. 