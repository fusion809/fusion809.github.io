### Fourth-order example
For instance, if we use the fourth-order approximation to $y''_i$ \cite{fornberg_classroom_1998}:
\begin{align*}
y''_i &= \dfrac{-y_{i+2}+16y_{i+1}-30y_i + 16y_{i-1}-y_{i-2}}{12h^2}.
\end{align*}
For $i=1$ and $i=n-1$, where one of these grid points is not defined, we would instead use \cite{fornberg_classroom_1998}:
\begin{align*}
y''_1 &= \dfrac{11y_5 - 56y_4 + 114y_3 - 104y_2+35y_1}{12h^2} \\
y''_{n-1} &= \dfrac{35y_{n-1}-104y_{n-2}+114y_{n-3}-56y_{n-4}+11y_{n-5}}{12h^2}.
\end{align*}
This scheme was used in Code Listing \coderef{findiff4th}.

\codelisting{findiff4th}{Implementation of the fourth-order finite difference method for $y''=-y$, $y(0)=y(2\pi)=1$.}{./code/findiff4th}{fidello/code/findiff4th.jl}
Which produces the output:
\output{./code/findiff4th}
As we can see, it is more accurate, but definitely not perfect. 