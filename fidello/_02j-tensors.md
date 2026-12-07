## Tensors
As previously said, tensors generalize matrices to higher dimensions. Scalars are rank-zero tensors; vectors are rank-one tensors; matrices are rank-two tensors; and so on. Typically they are represented with subscripts and/or superscripts. The number of subscripts/superscripts is equal to the rank of the tensor. For instance, one of the most important tensors in physics and differential geometry is the metric tensor, $g_{ab}$. As you can see, it is a rank-two tensor, that is, a matrix. It helps us specify distance in different coordinate systems and geometries. We typically use $x^a$ to denote our position vector. Specifically, if we wish to calculate an infinitesimal distance $ds$ using $dx^a$:
\begin{align*}
ds^2 &= \sum_{a} \sum_{b} g_{ab} dx^a dx^b.
\end{align*}
This can be expressed more compactly using Einstein summation notation as:
\begin{align*}
ds^2 &= g_{ab} dx^a dx^b.
\end{align*}
In the Einstein summation notation, if we have an index appear in a subscript as well as a superscript within the same term, we sum over that index. So in the above equation because $a$ and $b$ appear in both a subscript and superscript, we sum over both of them. When we are in the Cartesian coordinate system with a perfectly flat geometry, the metric tensor is actually the identity matrix. Hence:
\begin{align*}
ds^2 = dx^2 + dy^2 + dz^2.
\end{align*}
This concept of distance is extended in relativity to provide a measure of distance in spacetime, which is also known as proper time. In relativity, we usually use Greek letters for subscripts and superscripts when they include elements for both space and time though.