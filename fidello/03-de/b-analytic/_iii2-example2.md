## Example: $y''-xy=0$
Let us try to solve the Airy equation $y''-xy=0$ using the power series method. Differenting $y'$ again to get $y''$ yields:
\begin{align*}
y'' &= \sum_{n=2}^{\infty} a_n n (n-1) x^{n-2} \\
&= \sum_{n=0}^{\infty} a_{n+2} (n+2)(n+1) x^n.
\end{align*}
As for $xy$ it is:
\begin{align*}
xy &= \sum_{n=0}^{\infty} a_n x^{n+1} \\
&= \sum_{n=1}^{\infty} a_{n-1} x^{n}.
\end{align*}
Hence our ODE becomes:
\begin{align*}
\sum_{n=0}^{\infty} a_{n+2} (n+2)(n+1) x^n - \sum_{n=1}^{\infty} a_{n-1} x^{n} &= 0 \\
2a_2 + \sum_{n=1}^{\infty} \left( a_{n+2} (n+2)(n+1) - a_{n-1} \right) x^{n} &= 0.
\end{align*}
Equating coefficients of like powers of $x$ on both sides yields $a_2=0$ and:
\begin{align*}
a_{n+2} &= \dfrac{a_{n-1}}{(n+2)(n+1)} \\
&= \dfrac{a_{n-4}}{(n+2)(n+1)(n-1)(n-2)} \\
&= \dfrac{a_{n-7}}{(n+2)(n+1)(n-1)(n-2)(n-4)(n-5)} \\
&= \dfrac{a_{n+2-3k}}{\prod_{i=0}^{k-1}(n+2-3i)(n+1-3i)}.
\end{align*}
Decrementing $n+2$ to $n$ yields:
\begin{align*}
a_n &= \dfrac{a_{n-3k}}{\prod_{i=0}^{k-1}(n-3i)(n-1-3i)}.
\end{align*}
Okay, if $n$ is divisible by three, then the maximum $k$ value possible is $k=\dfrac{n}{3}$. Hence:
\begin{align*}
a_n &= \dfrac{a_0}{\prod_{i=0}^{\frac{n}{3}-1}(n-3i)(n-1-3i)}.
\end{align*}
It is important to note that this will only hold for $n\geq 3$, as otherwise our product upper bound will be less than the lower bound. Although, interestingly products with upper bounds less than lower bounds equal one, so this will allow us to extend this to $n=0$ as well. 

If $n-1$ is divisible by three, then $k=\dfrac{n-1}{3}$ and:
\begin{align*}
a_n &= \dfrac{a_1}{\prod_{i=0}^{\frac{n-1}{3}-1}(n-3i)(n-1-3i)}.
\end{align*}

As for $n-2$ is divisible by three, then $k=\dfrac{n-2}{3}$ and:
\begin{align*}
a_n &= \dfrac{a_2}{\prod_{i=0}^{\frac{n-2}{3}-1}(n-3i)(n-1-3i)} \\
&= 0.
\end{align*}
$a_n$ equals $0$ for this situation because $a_2=0$.

Hence:
\begin{align*}
a_n &= \left\{ \begin{array}{lll}
\dfrac{a_0}{\prod_{i=0}^{\frac{n}{3}-1}(n-3i)(n-1-3i)} & \iff n \bmod 3 & = 0 \\[1.2em]
\dfrac{a_1}{\prod_{i=0}^{\frac{n-1}{3}-1}(n-3i)(n-1-3i)} & \iff n \bmod 3 & = 1 \\[1.2em]
0 & \iff n \bmod 3 & = 2
\end{array} \right.
\end{align*}
If you need help understanding the symbols above, see the [Mathematical symbols](/fidello/02-prereq/a-symbols/) section. To represent these three possibilities in our sum, we can replace $n=3k$ for $n \bmod 3=0$ and $n=3k+1$ for $n\bmod 3=1$ and sum over $k=0$ to $k=\infty$. As for the $n\bmod 3 = 2$ possibility, since it is just zero we will omit it.

\begin{align*}
y &= \sum_{k=0}^{\infty} \dfrac{a_0 x^{3k}}{\prod_{i=0}^{k-1}(3k-3i)(3k-1-3i)} + \sum_{k=0}^{\infty} \dfrac{a_1 x^{3k+1}}{\prod_{i=0}^{k-1}(3k+1-3i)(3k-3i)} \\
&= \sum_{k=0}^{\infty} x^{3k} \left(\dfrac{a_0}{\prod_{i=0}^{k-1}(3k-3i)(3k-1-3i)} + \dfrac{a_1 x}{\prod_{i=0}^{k-1}(3k+1-3i)(3k-3i)}\right).
\end{align*}

Substituting in $x=0$ yields:
\begin{align*}
y(0) &= a_0.
\end{align*}
If we differentiate $y$, we get:
\begin{align*}
y' &= \sum_{k=0}^{\infty} x^{3k-1} \left(\dfrac{3ka_0}{\prod_{i=0}^{k-1}(3k-3i)(3k-1-3i)} + \dfrac{(3k+1)a_1 x}{\prod_{i=0}^{k-1}(3k+1-3i)(3k-3i)}\right).
\end{align*}
Substituting in $x=0$ yields:
\begin{align*}
y'(0) &= a_1.
\end{align*}
Hence we can write $y$ as:
\begin{align*}
y &= \sum_{k=0}^{\infty} x^{3k} \left(\dfrac{y(0)}{\prod_{i=0}^{k-1}(3k-3i)(3k-1-3i)} + \dfrac{y'(0) x}{\prod_{i=0}^{k-1}(3k+1-3i)(3k-3i)}\right).
\end{align*}
We can simplify the denominator a little using the fact that:
\begin{align*}
\prod_{i=0}^{k-1}(3k-3i)(3k-1-3i) &= \dfrac{(3k)!}{\prod_{i=0}^{k-1}(3k-2-3i)} \\
\prod_{i=0}^{k-1}(3k+1-3i)(3k-3i) &= \dfrac{(3k+1)!}{\prod_{i=0}^{k-1}(3k-1-3i)}.
\end{align*}
Hence we can rewrite $y$ as:
\begin{align*}
y &= \sum_{k=0}^{\infty} x^{3k} \left(\dfrac{y(0)\prod_{i=0}^{k-1}(3k-2-3i)}{(3k)!} + \dfrac{y'(0) x\prod_{i=0}^{k-1}(3k-1-3i)}{(3k+1)!}\right) \\
&= \sum_{k=0}^{\infty} x^{3k} \left(\dfrac{y(0)\prod_{i=0}^{k-1}(3k-2-3i)}{(3k)!} + \dfrac{y'(0) x\prod_{i=0}^{k-1}(3k-1-3i)}{(3k+1)!}\right).
\end{align*}