### Integration
Integration provides us a way of calculating the area between the curve of a function $f(x)$ and the $x$-axis over a specified interval $x\in[a,b]$. 

If we do not know how to calculate the area under a specific curve, $f(x)$, we could create several rectangles and put them under our curve and use these rectangles, whose area we can easily calculate as just width times height, to approximate the area under the curve. Say we wish to find the area under $f(x)$ for $x$ between $a$ and $b$, which we can write as $x\in [a,b]$. Say we want to use two rectangles to approximate this area. Then we would have a rectangle from $x=a$ to $x=\dfrac{a+b}{2}$ and another from $x=\dfrac{a+b}{2}$ to $x=b$. Say we select the height of the triangle to match our function exactly at its left side. Hence the first rectangle will have height $f(a)$ and the second will have height $f\left(\dfrac{a+b}{2}\right)$. As for the width of our rectangles, that would be $\dfrac{b-a}{2}$, which is half the width of the interval $[a,b]$. Hence our rectangle area would be:
\begin{align*}
\mathrm{Area} &= f(a) \times \dfrac{b-a}{2} + f\left(\dfrac{a+b}{2}\right) \times \dfrac{b-a}{2}.  
\end{align*}
If we wanted to improve this approximation, we would use even more rectangles. Say we want to use $n$ rectangles. Then each rectangle would have width $h=\dfrac{b-a}{n}$. The $i$th rectangle would start at $x_i=a+hi$. Hence our area formula would be:
\begin{align*}
\mathrm{Area} &= \sum_{i=1}^n f\left(a+\dfrac{(b-a)i}{n}\right) \dfrac{b-a}{n}.
\end{align*}
If we wanted a perfect approximation to the area we would have to take the limit as $n$ approaches infinity, as in this case we would be using an infinite number of infinitesimal rectangles. In this limit, our sum becomes an integral, denoted by an elongated S, $\int$. 
Specifically, we denote this limited sum as:
\begin{align*}
\mathrm{Area} &= \int_a^b f(x) dx
\end{align*}
I should say that if the area is above the $x$-axis, the integral will be positive; if it is below the $x$-axis, the integral will be negative. How do we calculate this integral in practice? We use a process called antidifferentiation. See, derivatives and integrals are actually exact opposites to each other. Hence:
\begin{align*}
\int_a^b f'(x) dx &= f(b)-f(a).
\end{align*}
This is known as the fundamental theorem of calculus.

So to integrate a function, we merely need to antidifferentiate it and evaluate the difference between its value at our bounds ($x=a$ and $x=b$ for the above integral). We denote this process as:
\begin{align*}
\int_a^b f(x) dx &= \left[F(x)\right]_a^b \\
&= F(b)-F(a).
\end{align*}
Where $F(x)$ is the antiderivative of $f(x)$. As antidifferentiation is the opposite process to differentiation:
\begin{align*}
\int x^n dx &= \dfrac{x^{n+1}}{n+1} + C \\
\int f(x) + g(x) dx &= \int f(x) dx + \int g(x) dx \\
\int \cos{x} dx &= \sin{x} + C \\
\int \sin{x} dx &= -\cos{x} + C \\
\int e^x dx &= e^x + C.
\end{align*}
Where $C$ is an arbitrary constant of integration. As we saw earlier, differentiation deletes constants, as the derivative of any constant is zero. That is why antidifferentiation *creates* constants, as it is the opposite of differentiation. 