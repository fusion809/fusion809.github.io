### Rearranging and integrating
Many especially simple ODEs can be solved by simply rearranging our ODE and integrating where necessary to remove derivatives. 

#### Example: Equation \eqref{firstDE}
For Equation \eqref{firstDE}, there would be a few ways we could solve this differential equation. As luckily each of the adjectives we used to describe it implies it should be easy to solve. One option is we could divide both sides by $y$ and integrate on $x$:
\begin{align*}
\int \dfrac{\dfrac{dy}{dx}}{y} dx &= \int dx.
\end{align*}
$\dfrac{dy}{dx}dx=dy$ hence:
\begin{align*}
\int \dfrac{dy}{y} &= \int dx \\
\ln{y} &= x + C.
\end{align*}
Exponentiating both sides yields:
\begin{align*}
y &= e^{x+C}.
\end{align*}
Note that we have one unknown constant, $C$. This is a product of how derivatives delete constants and is why we need initial, boundary or other conditions to uniquely determine our solution. For instance, if $y(0)=1$, then we can substitute this into our solution to find $C$.
\begin{align*}
1 &= e^{0+C} \\
e^C &= 1 \\
\implies C &= 0.
\end{align*}
Hence:
\begin{align*}
y &= e^x.
\end{align*}

#### Example: $y''=y$
This ODE is second-order, so an important first step will be trying to reduce the order of the derivative by one.

\begin{align*}
y'' &= \dfrac{dy'}{dy} \dfrac{dy}{dt} \\
&= \dfrac{dy'}{dy} y' \\
&= \dfrac{1}{2} \dfrac{d(y')^2}{dy}.
\end{align*}
Hence if we integrate $y''=y^2$ on $y$ we should get:
\begin{align*}
\dfrac{1}{2} (y')^2 &= \dfrac{y^2}{2} + C_1 \\
(y')^2 &= y^2 + C_1 \\
\implies \dfrac{dy}{dx} &= \pm \sqrt{y^2 + C_1}.
\end{align*}
Keeping in mind that $C_1$ is arbitrary, which is why it absorbed some constants without changing. Dividing both sides by $\sqrt{y^2 + C_1}$ and integrating on $x$ yields:
\begin{align*}
\int \dfrac{dy}{\sqrt{y^2 + C_1}} &= \int \pm dx \\
\log{(y+\sqrt{y^2+C_1})} &= \pm x\pm C_2 \\
y+\sqrt{y^2+C_1} &= e^{\pm x\pm C_2} \\
\sqrt{y^2+C_1} &= e^{\pm x \pm C_2} - y \\
y^2+C_1 &= (e^{\pm x \pm C_2} - y)^2 \\
&= e^{\pm 2x+2C_2} - 2ye^{\pm x \pm C_2} + y^2 \\
\implies 2ye^{\pm x \pm C_2} &= e^{\pm 2x \pm 2C_2} - C_1 \\
y &= \dfrac{e^{\pm x \pm  C_2}}{2} - \dfrac{C_1}{2e^{\pm x \pm C_2}} \\
&= \dfrac{e^{\pm x \pm  C_2}}{2} - \dfrac{C_1}{2}e^{\mp x \mp  C_2}.
\end{align*}
If we impose the initial conditions $y(0)=0$ and $y'(0)=1$, we get:
\begin{align*}
0 &= \dfrac{e^{\pm C_2}}{2} - \dfrac{C_1}{2}e^{\mp C_2}.
\end{align*}
For the sake of simplicity, we will choose $+C_2$ for the first exponent and hence $-C_2$ for the second. 
\begin{align*}
0 &= \dfrac{e^{ C_2}}{2} - \dfrac{C_1}{2}e^{- C_2}.
\end{align*}
Multiplying both sides by $e^{C_2}$ yields:
\begin{align*}
0 &= \dfrac{e^{2C_2}}{2} - \dfrac{C_1}{2} \\
\implies C_1 &= e^{2C_2}.
\end{align*}
Hence:
\begin{align*}
y &= \dfrac{e^{x+C_2}}{2} - \dfrac{e^{2C_2}}{2}e^{-x - C_2} \\
&= \dfrac{e^{x+C_2}}{2} - \dfrac{e^{-x + C_2}}{2} \\
&= e^{C_2} \sinh{x}.
\end{align*}
As $\sinh{x}$, the hyperbolic sine function, is defined as equalling $\dfrac{e^x-e^{-x}}{2}$. Next we shall enforce that $y'(0)=1$:
\begin{align*}
\dfrac{dy}{dx} &= e^{C_2} \cosh{x} \\
y'(0) &= 1 \\
\implies C_2 &= 0.
\end{align*}
Hence:
\begin{align*}
y(x) = \sinh{x}.
\end{align*}