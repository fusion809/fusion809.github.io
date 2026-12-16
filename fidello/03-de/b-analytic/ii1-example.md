#### Example: $y''+y'=\cos{x}$
Say we have:
\begin{align*}
y'' + y' = \cos{x}.
\end{align*}
We could integrate both sides:
\begin{align*}
y' + y &= \sin{x} + C_1
\end{align*}
Hence our integrating factor must be:
\begin{align*}
I(x) &= e^{\int 1 dx} \\
&= e^{x+C_0} \\
&= C_0 e^{x}.
\end{align*}
The $C_0$ between the last two lines are not the same, as $C_0\neq e^{C_0}$. However, because they are arbitrary constants we do not need to keep them strictly the same between these lines. 
\begin{align*}
\dfrac{d}{dx} (C_0 e^x y(x)) &= C_0 e^x \sin{x} + C_1 C_0 e^{x} \\
C_0 e^xy(x) &= C_0 \int (e^x \sin{x} + C_1 e^{x}) dx.
\end{align*}
Dividing both sides by $C_0$ we get:
\begin{align*}
e^xy(x) &= \int (e^x \sin{x} + C_1 e^{x}) dx.
\end{align*}
Via Euler's formula, we obtain $\sin{x} = \dfrac{e^{ix}-e^{-ix}}{2i}$. Hence:
\begin{align*}
\int e^x \sin{x} dx &= \int e^x \dfrac{e^{ix}-e^{-ix}}{2i} dx \\
&= -\dfrac{i}{2} \int e^{(i+1)x}-e^{(1-i)x} dx \\
&= -\dfrac{i}{2} \left[ \dfrac{e^{(i+1)x}}{i+1}-\dfrac{e^{(1-i)x}}{1-i} \right] + C_2 \\
&= -\dfrac{i}{2} \left[ \dfrac{e^{(i+1)x}(1-i)}{2}-\dfrac{e^{(1-i)x}(1+i)}{2} \right] + C_2 \\
&= \dfrac{e^x}{4i} \left[(e^{ix} - e^{-ix}) -i(e^{ix}+e^{ix})\right] + C_2 \\
&= \dfrac{e^x \sin{x}}{2} - \dfrac{e^x \cos{x}}{2} + C_2. 
\end{align*}
Alternatively, we could have tackled this integral via integration by parts. Hence our differential equation becomes:
\begin{align*}
e^x y(x)  &= \dfrac{e^x \sin{x}}{2} - \dfrac{e^x \cos{x}}{2} + C_2 + C_1e^{x} \\
y(x) &= \dfrac{\sin{x}}{2} - \dfrac{\cos{x}}{2} + C_1 + C_2 e^{-x}.
\end{align*}