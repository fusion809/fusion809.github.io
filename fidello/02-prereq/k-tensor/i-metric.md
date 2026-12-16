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