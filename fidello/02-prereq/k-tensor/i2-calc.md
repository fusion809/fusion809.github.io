#### Calculating the metric tensor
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