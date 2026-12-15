## Single-variable calculus
To understand this article, you need to be familiar with single-variable calculus, specifically differentiation, integration, limits, and summation notation. If I am honest, I do not expect this section to be a sufficient introduction to these topics if you are unfamiliar with them, but this should serve as a sufficient refresher, at least. 

### Functions
Functions take at least one number as input, say $x$, and return exactly one output number. For instance, if:
\begin{align*}
f(x) &= x^2.
\end{align*}
$f(x)$ takes a number, $x$, and returns another number $x^2$. Say, for instance, you give $f$ the number 1, which we write as $f(1)$. Then you will get the number $1^2=1$ as output for the function. This is a single-variable function, as it only takes a single input. It is possible for functions to have multiple inputs. We can also write our functions by letting $y=f(x)$ and then defining what $y$ is. For instance, we could write $y=x^2$ and this would be the same function as the $f(x)$ we previously defined and would form a parabola centred on the origin in the Cartesian plane. Figure \figref{parabola} is a plot of this function.

\figure{parabola}{right}{600px}{/fidello/Parabola.svg}{Rough plot of a parabola.}

An important quality of functions, however, is that they must only return one value for each value of their inputs. This is why the equation of a circle of radius $r$ centred on the origin:
\begin{align*}
x^2 + y^2 = r^2
\end{align*}
is not a function. As every value of $x$ does not correspond to a single value of $y$; instead it corresponds to two values of $y$. Figure \figref{circle} is a plot of this function.

\figure{circle}{left}{600px}{/fidello/Circle.svg}{Plot of the circle.}

As if we rearrange this to express $y$ as the subject of the equation, we get:
\begin{align*}
y &= \pm \sqrt{r^2-x^2}.
\end{align*}
The $\pm$ means that $y$ can take on two sets of values. It can take on $\sqrt{r^2-x^2}$ or $-\sqrt{r^2-x^2}$. 

### Limits
Limits provide us a way to define a function's value at a point where the function may not be defined. Say we have the function $f(x)=\dfrac{\sin{x}}{x}$ and we wanted to know what $f(0)$ is. Substiting $x=0$ into $f(x)$ would give $\dfrac{0}{0}$, which is undefined. Limits provide us a way of getting around this issue. To define $f(0)$ we could find $\lim_{x\rightarrow 0} \dfrac{\sin{x}}{x}$. This is read as "the limit of sine x over x as x approaches 0". An interesting quality of $\sin{x}$ is that when $x$ is close to $0$, $\sin{x}$ is well approximated by $x$. Hence we could rewrite our limit as:
\begin{align*}
\lim_{x\rightarrow 0} \dfrac{\sin{x}}{x} &= \lim_{x\rightarrow 0}\dfrac{x}{x} \\
&= \lim_{x\rightarrow 0} 1.
\end{align*}
Now our limiting function no longer depends on $x$, so our limit is just going to be 1. Hence $f(0)=1$, if we define it through this limit.

### Derivatives
The derivative of a single-variable function is another function that defines its instantaneous rate of change with respect to that variable. Remember from your study of linear functions of the form $y=mx+c$ that the gradient (or rate of change) of such a function, $m$, is just its rise over run. Well, derivatives provide us a way to define the gradient for nonlinear functions. 

The definition of a derivative starts off with us attempting to answer a pretty simple question: how can we define the gradient of a nonlinear function at a particular point, $x_0$? One option is we could take the rise over run of a function over an interval around $x_0$. Say this interval is $[x_0,x_0+h]$. Then we could define our gradient (which we will denote as $m$ in a way analogous to how we do with linear functions) as:
\begin{align*}
m &= \dfrac{\mathrm{rise}}{\mathrm{run}} \\
&= \dfrac{f(x_0+h)-f(x_0)}{x_0+h-x_0} \\
&= \dfrac{f(x_0+h)-f(x_0)}{h}.
\end{align*}
Then a natural question arises: what value of $h$ should we choose to get the most representative value of $m$? That is, the value of $m$ that most accurately measures the gradient of $f(x)$ at $x=x_0$? Well, if we want the gradient at the point $x_0$, would it not make sense to make $h$ as small as possible? After all, $m$ must also be affected by the rate of change of $f(x)$ at $x=x_0+h$, given $f(x_0+h)$ is also in our calculation. So making $h$ as small as possible should make $m$ more purely the rate of change at $x=x_0$.

So what we will do to find $m$ as accurately as possible is we will take the limit of our equation for $m$ as $h$ approaches $0$. 
\begin{align*}
m &= \lim_{x\rightarrow 0} \dfrac{f(x_0+h)-f(x_0)}{h}.
\end{align*}
This is, in fact, the definition of the derivative. Specifically, if we denote the derivative of $f(x)$ at $x=x_0$ as $f'(x_0)$ or $\dfrac{df}{dx} \Big|_{x=x_0}$ then:
\begin{align*}
f'(x_0) &= \lim_{x\rightarrow 0} \dfrac{f(x_0+h)-f(x_0)}{h}.
\end{align*}

We can differentiate a function using this limit definition, but there are also several rules for differentiation that make it faster to perform. Some examples are included below:
\begin{align}
\dfrac{d}{dx} c &= 0 \label{constdiff}\\
\dfrac{d}{dx} x^n &= nx^{n-1} \label{powerrulediff}\\
\dfrac{d}{dx} (f(x)+g(x)) &= f'(x) + g'(x) \label{addrulediff}\\
\dfrac{d}{dx} (f(x)-g(x)) &= f'(x) - g'(x) \label{subrulediff}\\
\dfrac{d}{dx} e^{x} &= e^{x} \label{expdiff}\\
\dfrac{d}{dx} \cos{x} &= -\sin{x} \label{cosdiff}\\
\dfrac{d}{dx} \sin{x} &= \cos{x} \label{sindiff}\\
\dfrac{d}{dx} \tan{x} &= \sec^2{x} \label{tandiff}\\
\dfrac{d}{dx} \ln{x} &= \dfrac{1}{x} \label{lndiff}\\
\dfrac{d}{dx} (uv) &= u'v + uv' \label{proddiff}\\
\dfrac{d}{dx} (\dfrac{u}{v}) &= \dfrac{u'v-uv'}{v^2} \label{quotdiff}\\
\dfrac{d}{dx} f(u) &= \dfrac{df}{du} \dfrac{du}{dx}. \label{chaindiff}
\end{align}
Where $c$ is a constant, $u$ and $v$ are functions of $x$ and $f(u)$ is a function of $u$. Equation \eqref{powerrulediff} is known as the power rule of differentiation. Equation \eqref{proddiff} is known as the product rule of differentiation. Equation \eqref{quotdiff} is known as the quotient rule of differentiation. Equation \eqref{chaindiff} is known as the chain rule of differentiation. 

As the derivative is the rate of change of our function, the points where it equals zero correspond to the turning points of our original function. For instance, consider the parabola $y=x^2$. At $x=0$, the function has a turning point as it reaches its minimum. If we differentiate $x^2$, we get $2x$ and we see that $x=0$ makes this derivative equal zero. We can determine the nature of turning points &mdash; whether they are maximums or minimums &mdash; by differentiating again to get the second derivative. For our parabola function, we get $y''=2$. Since this is positive at $x=0$, we have a minimum. If the second derivative was negative at $x=0$, we would have a maximum at $x=0$. 

#### Example: differentiate $x^3 + 3xe^x$
So we will differentiate the $x^3$ and $3xe^x$ terms separately as Equation \eqref{addrulediff} indicates we can. Applying Equation \eqref{powerrulediff} to the first term yields $3x^2$. As for the second term, it is a product between two functions &mdash; $3x$ and $e^x$, respectively &mdash; so we will apply the product rule. Let $u=3x$ and $v=e^x$. Hence $u'=3$ and $v'=e^x$. So the derivative of $x^3+3xe^x$ is:
\begin{align*}
\dfrac{d}{dx} \left(x^3+3xe^x\right) &= 3x^2 + 3e^x + 3xe^x \\
&= 3x^2 + 3e^x (1+x).
\end{align*}

#### Example: find the turning point(s) of $x^4-20x^2+64$ and classify them
Differentiating $x^4-20x^2+64$ requires the application of the power rule and Equation \eqref{addrulediff}. Its derivative should be:
\begin{align*}
\dfrac{d}{dx} \left(x^4-20x^2+64\right) &= 4x^3 - 40x \\
&= 4x(x^2-10).
\end{align*}
Setting this to zero to find stationary points:
\begin{align*}
4x(x^2-10) &= 0.
\end{align*}
Applying the null factor law (if two things multiply to zero, at least one of them must be zero), we get:
\begin{align*}
4x &= 0 \\
x &= 0 \\
x^2 - 10 &= 0
x^2 &= 10 \\
x &= \pm sqrt{10}.
\end{align*}
Hence we have three stationary points: $x=-\sqrt{10}$, $x=0$ and $x=\sqrt{10}$. Next, we will find the second derivative and substitute these $x$ values into it to determine the nature of our stationary points. The second derivative is:
\begin{align*}
\dfrac{d^2}{dx^2} (x^4-20x^2+64) &= 12x^2 - 40.
\end{align*}
Notice how $x$ only appears in this expression as a square. If you square a negative number, you get the same result as squaring the corresponding positive number. Hence $x=-\sqrt{10}$ and $x=\sqrt{10}$ will give us the same second derivative. Substituting in $x=\pm \sqrt{10}$ yields:
\begin{align*}
\dfrac{d^2}{dx^2} (x^4-20x^2+64) \Big|_{x=\pm\sqrt{10}} &= 12 (\pm\sqrt{10})^2 - 40 \\
&= 12(10) - 40 \\
&= 80.
\end{align*}
As this is positive, these are minimums for $x^4-20x^2+64$. As for $x=0$, we get:
\begin{align*}
\dfrac{d^2}{dx^2} (x^4-20x^2+64) \Big|_{x=0} &= 12(0)^2-40 \\
&= - 40.
\end{align*}
Hence $x=0$ is a maximum of $x^4 - 20x^2 + 64$. Finally, we will determine the coordinates of these turning points. As our original function has only even powers of $x$ and even powers return the same result for both positive and negative inputs, $x=\sqrt{10}$ and $x=-\sqrt{10}$ will yield the same $y$ value. So let's substitute $x=\sqrt{10}$ into $x^4-20x^2+64$:
\begin{align*}
\left( \sqrt{10} \right)^4 - 20 \left( \sqrt{10} \right)^2 + 64 &= (10)^2 - 20(10) + 64 \\
&= 100 - 200 + 64 \\
&= -36.
\end{align*}
As for $x=0$, we get 64. Hence our three turning points are $(-\sqrt{10}, -36)$ (minimum), $(0, 64)$ (maximum) and $(\sqrt{10}, -36)$ (minimum). 

### Summation notation
If we wish to compactly write a sum (or addition) of a list of numbers, we can use the $\sum$ notation. Specifically, if we wish to sum over $a_0$, $a_1$, $a_2$, $a_3$, ..., $a_n$, we would write this as:
\begin{align*}
\sum_{i=0}^n a_i.
\end{align*}
This means we sum over $a_i$ when $i=0$, $i=1$, $i=2$, ..., $i=n$. For instance, if you wanted to add up 1, 2, 3, 4, ..., 10, you could denote this using the notation:
\begin{align*}
\sum_{i=1}^{10} i.
\end{align*}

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
I should say that if the area is above the $x$-axis, the integral will be positive; if it is below the $x$-axis, the integral will be negative. How do we calculate this integral in practice? We use a process called antidifferentiation. See, derivatives and integrals are actually exact opposites to each other. So to integrate a function, we merely need to antidifferentiate it and evaluated the difference between its value at our bounds ($x=a$ and $x=b$ for the above integral). We denote this process as:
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

#### Example: find the area between $x=0$ and $x=1$ under the curve $f(x)=x^2+4$. 
\begin{align*}
\mathrm{Area} &= \int_0^1 x^2 + 4 dx \\
&= \left[\dfrac{x^3}{3} + 4x\right]_0^1 \\
&= \dfrac{1^3}{3} + 4(1) - \left(\dfrac{0^3}{3} + 4(0)\right) \\
&= \dfrac{1}{3} + 4 \\
&= \dfrac{13}{3}.
\end{align*}

#### Integration by substitution
The integral equivalent to Equation \eqref{chaindiff} is called integration by substitution. In it, we attempt to change our variable of integration. Say, for instance, that we have the integral:
\begin{align*}
\int e^{\cos{x}} \sin{x} dx.
\end{align*}
We would use $u=\cos{x}$ as our new variable. Then $du=\dfrac{du}{dx}dx$. $\dfrac{du}{dx}=-\sin{x}$. Hence $du=-\sin{x}dx$ and $\sin{x}dx=-du$. Hence our integral becomes:
\begin{align*}
\int e^{\cos{x}} \sin{x} dx &= \int e^u \cdot -du \\
&= -\int e^u du \\
&= -e^u + C \\
&= -e^{\cos{x}} + C.
\end{align*}

#### Integration by parts
Integration by parts is essentially the integral counterpart to the product rule of differentiation (Equation \eqref{proddiff}). In it, we apply the formula:
\begin{align*}
\int u v' dx &= uv - \int u'vdx.
\end{align*}
Which can be more succinctly written as:
\begin{align*}
\int udv &= uv - \int v du.
\end{align*}
For instance, if we are integrating:
\begin{align*}
\int x \ln{x} dx
\end{align*}
we can call $u=x$ and $v'=\ln{x}$. Hence $u'=1$ and $v=x\ln{x}-x$. Hence:
\begin{align*}
\int x\ln{x} dx &= uv - \int u' v dx \\
&= x(x\ln{x}-x) - \int 1\cdot (x\ln{x}-x) dx\\
&= x^2 \ln{x} - x^2 - \left(\int x\ln{x}dx - \int xdx\right)\\
&= x^2 \ln{x} - x^2 - \int x\ln{x}dx + \frac{1}{2}x^2\\
&= x^2 \ln{x} - \frac{1}{2}x^2 - \int x\ln{x}dx.
\end{align*}
Adding $\displaystyle \int x \ln{x} dx$ to both sides yields:
\begin{align*}
2\int x\ln{x} dx &= x^2 \ln{x} - \dfrac{x^2}{2} + C\\
\int x\ln{x} dx &= \dfrac{x^2 \ln{x}}{2} - \dfrac{x^2}{4} + C.
\end{align*}