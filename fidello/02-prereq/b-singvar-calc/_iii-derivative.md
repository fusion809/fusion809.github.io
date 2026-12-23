# Derivatives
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

We can differentiate a function using this limit definition (which is called differentiation by first principles), but there are also several rules for differentiation that make it faster to perform. Some examples are included below:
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
Where $c$ is a constant, $u$ and $v$ are functions of $x$ and $f(u)$ is a function of $u$. Equation \eqref{powerrulediff} is known as the power rule of differentiation. Equation \eqref{proddiff} is known as the product rule of differentiation. Equation \eqref{quotdiff} is known as the quotient rule of differentiation. Equation \eqref{chaindiff} is known as the chain rule of differentiation. $\sec{x}$ is the secant function &mdash; it is equal to the reciprocal of the cosine function. In other words:
\begin{align*}
\sec{x} &= \dfrac{1}{\cos{x}}.
\end{align*}
As for $\sec^2{x}$, it is the square of the secant function. So
\begin{align*}
\sec^2{x} &= \left(\dfrac{1}{\cos{x}}\right)^2.
\end{align*}

As the derivative is the rate of change of our function, the points where it equals zero correspond to the turning points of our original function. For instance, consider the parabola $y=x^2$. At $x=0$, the function has a turning point as it reaches its minimum. If we differentiate $x^2$, we get $2x$ and we see that $x=0$ makes this derivative equal zero. We can determine the nature of turning points &mdash; whether they are maximums or minimums &mdash; by differentiating again to get the second derivative. For our parabola function, we get $y''=2$. Since this is positive at $x=0$, we have a minimum. If the second derivative was negative at $x=0$, we would have a maximum at $x=0$. 