#### Example: $y''-xy=0$
$y''$ is:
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
Hence $a_2=0$ and:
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
It is important to note that this will only hold for $n\geq 3$, as otherwise our product upper bound will be less than the lower bound. 

If $n-1$ is divisible by three, then $k=\dfrac{n-1}{3}$ and:
\begin{align*}
a_n &= \dfrac{a_1}{\prod_{i=0}^{\frac{n-1}{3}-1}(n-3i)(n-1-3i)}.
\end{align*}
It is important to note that this will only hold for $n\geq 4$, as otherwise our product upper bound will be less than the lower bound. 

As for $n-2$ is divisible by three, then $k=\dfrac{n-2}{3}$ and:
\begin{align*}
a_n &= \dfrac{a_2}{\prod_{i=0}^{\frac{n-2}{3}-1}(n-3i)(n-1-3i)} \\
&= 0.
\end{align*}
$a_n$ equals $0$ for this situation because $a_2=0$. It is important to note that this will only hold for $n\geq 5$, as otherwise our product upper bound will be less than the lower bound. 

Hence:
\begin{align*}
a_n &= \left\{ \begin{array}{lll}
a_0 & \iff n & = 0 \\[0.6em]
a_1 & \iff n & = 1 \\[0.6em]
0 & \iff n \bmod 3 & = 2 \\[0.6em]
\dfrac{a_0}{\prod_{i=0}^{\frac{n}{3}-1}(n-3i)(n-1-3i)} & \iff n \bmod 3 & = 0 \land n \geq 3 \\[1.2em]
\dfrac{a_1}{\prod_{i=0}^{\frac{n-1}{3}-1}(n-3i)(n-1-3i)} & \iff n \bmod 3 & = 1 \land n \geq 4.
\end{array} \right.
\end{align*}
If you need help understanding the symbols above, see the [Mathematical symbols](#Mathematical_symbols) section. To represent these three possibilities in our sum, we can sum over $k=1$ to $k=\infty$ and replace $n=3k$ for $n \bmod 3=0$ and $n=3k+1$ for $n\bmod 3=1$. As for the $n\bmod 3 = 2$ possibility, since it is just zero we will omit it.

\begin{align*}
y &= a_0 + a_1 x + \sum_{k=1}^{\infty} \dfrac{a_0 x^{3k}}{\prod_{i=0}^{k-1}(3k-3i)(3k-1-3i)} + \sum_{k=1}^{\infty} \dfrac{a_1 x^{3k+1}}{\prod_{i=0}^{k-1}(3k+1-3i)(3k-3i)} \\
&= a_0 + a_1 x + \sum_{k=1}^{\infty} x^{3k} \left(\dfrac{a_0}{\prod_{i=0}^{k-1}(3k-3i)(3k-1-3i)} + \dfrac{a_1 x}{\prod_{i=0}^{k-1}(3k+1-3i)(3k-3i)}\right).
\end{align*}

Substituting in $x=0$ yields:
\begin{align*}
y(0) &= a_0.
\end{align*}
If we differentiating $y$ we get:
\begin{align*}
y' &= a_1 + \sum_{k=1}^{\infty} x^{3k-1} \left(\dfrac{3ka_0}{\prod_{i=0}^{k-1}(3k-3i)(3k-1-3i)} + \dfrac{(3k+1)a_1 x}{\prod_{i=0}^{k-1}(3k+1-3i)(3k-3i)}\right).
\end{align*}
Substituting in $x=0$ yields:
\begin{align*}
y'(0) &= a_1.
\end{align*}
Hence we can write $y$ as:
\begin{align*}
y &= y(0) + y'(0)x + \sum_{k=1}^{\infty} x^{3k} \left(\dfrac{y(0)}{\prod_{i=0}^{k-1}(3k-3i)(3k-1-3i)} + \dfrac{y'(0) x}{\prod_{i=0}^{k-1}(3k+1-3i)(3k-3i)}\right).
\end{align*}
We can simplify the denominator a little using the fact that:
\begin{align*}
\prod_{i=0}^{k-1}(3k-3i)(3k-1-3i) &= \dfrac{(3k)!}{\prod_{i=0}^{k-1}(3k-2-3i)} \\
\prod_{i=0}^{k-1}(3k+1-3i)(3k-3i) &= \dfrac{(3k+1)!}{\prod_{i=0}^{k-1}(3k-1-3i)}.
\end{align*}
Hence:
\begin{align*}
y &= y(0) + y'(0)x + \sum_{k=1}^{\infty} x^{3k} \left(\dfrac{y(0)\prod_{i=0}^{k-1}(3k-2-3i)}{(3k)!} + \dfrac{y'(0) x\prod_{i=0}^{k-1}(3k-1-3i)}{(3k+1)!}\right) \\
&= \sum_{k=0}^{\infty} x^{3k} \left(\dfrac{y(0)\prod_{i=0}^{k-1}(3k-2-3i)}{(3k)!} + \dfrac{y'(0) x\prod_{i=0}^{k-1}(3k-1-3i)}{(3k+1)!}\right).
\end{align*}
We combined the first two terms into the sum by noting that if the upper bound for the product is less than the bottom bound we define the product as equalling one. 