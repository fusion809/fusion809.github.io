## Multiple integrals
We have explored a little how differentiation is adapted to multivariable functions, I guess it is only fitting we also cover how integration changes. With a one-dimensional function, we can integrate with respect to a single variable, whereeas with a function with multiple different variables as inputs we can integrate with respect to each of these variables. 

We can also integrate with respect to volume in three-dimensional space, or surface area. Integrating with respect to volume when we are in Cartesian coordinates is equivalent to integrating on $x$, $y$ and $z$. We can also integrate with respect to area in two-dimensional space. Again, in Cartesian coordinates this would be the equivalent ot just integrating with respect to two of three of our Cartesian coordinates, such as $x$ and $y$. 

Say, for instance, we wished to integrate $x^2y \cos{z}$ with respect to $x$, $y$ and $z$ with the bounds $0 \leq x \leq 3$ and $0 \leq y \leq 2$ and $0 \leq z \leq 2\pi$. Then we would write this as:
\begin{align*}
\int_0^{2\pi} \int_0^2 \int_0^3 x^2 y \cos{z} dx dy dz &= \int_0^{2\pi} \int_0^2 \left[ \frac{x^3 y}{3} \cos{z} \right]_0^3 dy dz \\
&= \int_0^{2\pi} \int_0^2 \frac{27y}{3} \cos{z} dy dz \\
&= \int_0^{2\pi} \int_0^2 9y \cos{z} dy dz \\
&= \int_0^{2\pi} \left[ \frac{9y^2}{2} \cos{z} \right]_0^2 dz \\
&= \int_0^{2\pi} \frac{9(4)}{2} \cos{z} dz \\
&= \int_0^{2\pi} 18 \cos{z} dz \\
&= \left[ 18 \sin{z} \right]_0^{2\pi} \\
&= 0.
\end{align*}
Note how whenever we integrate with respect to a variable, we treat the other variables like they are constants. 