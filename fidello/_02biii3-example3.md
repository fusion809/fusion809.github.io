#### Example: differentiate $e^x$ from first principles
$f(x)=e^x$ hence $f'(x)$ is:
\begin{align*}
f'(x) &= \lim_{h\rightarrow 0} \dfrac{f(x+h)-f(x)}{h} \\
&= \lim_{h\rightarrow 0} \dfrac{e^{x+h}-e^x}{h} \\
&= \lim_{h\rightarrow 0} \dfrac{e^xe^h-e^x}{h} \\
&= \lim_{h\rightarrow 0} \dfrac{e^x(e^h-1)}{h} \\
&= e^x \lim_{h\rightarrow 0} \dfrac{e^h-1}{h}.
\end{align*}
How do we proceed from here? We use the definition of $e$ and $e^x$:
\begin{align*}
e^x &= \lim_{n\rightarrow \infty} \left(1+\dfrac{x}{n}\right)^n.
\end{align*}
Let $h=\dfrac{1}{n}$:
\begin{align*}
\lim_{n\rightarrow \infty} \dfrac{e^{\dfrac{1}{n}}-1}{\dfrac{1}{n}} &= \lim_{n\rightarrow \infty} n\left(e^{\dfrac{1}{n}}-1\right) \\
&= \lim_{n\rightarrow \infty} n\left(\left(1+\dfrac{1}{n^2}\right)^n-1\right) \\
&= \lim_{n\rightarrow \infty} n\left(\sum_{i=0}^{n} \binom{n}{i} \dfrac{1}{n^{2(n-i)}}-1\right).
\end{align*}
Let $j=n-i$:
\begin{align*}
\lim_{h\rightarrow 0} \dfrac{e^h-1}{h} &= \lim_{n\rightarrow \infty} n\left(\sum_{j=0}^{n} \binom{n}{j} \dfrac{1}{n^{2j}}-1\right).
\end{align*}
Let us work on the binomial coefficient:
\begin{align*}
\binom{n}{j} &= \dfrac{n(n-1)(n-2)(n-3)\dots (n-j+1)}{j!} \\
&\leq  \dfrac{n^j}{j!}.
\end{align*}
Hence:
\begin{align*}
\binom{n}{j} \dfrac{1}{n^{2j}} &\leq \dfrac{n^j}{j! n^{2j}} \\
&\leq \dfrac{1}{j!n^j}.
\end{align*}
As $n\rightarrow \infty$ only the $j=0$ term will not go to zero. The $j=1$ will go to zero, but not faster than the $n$ multiplier will go to infinity. All other terms will go to zero faster than the $n$ multiplier goes to infinity. Hence:
\begin{align*}
\lim_{n\rightarrow \infty} n\left(\sum_{j=0}^{n} \binom{n}{j} \dfrac{1}{n^{2j}}-1\right) &\leq \lim_{n\rightarrow \infty} n\left(\sum_{j=0}^{n} \binom{n}{j} \dfrac{1}{j! n^{j}}-1\right) \\
&\leq \lim_{n\rightarrow \infty} n\left(1+\dfrac{1}{n}+\dfrac{1}{2n^2}+\dots-1\right) \\
&\leq \lim_{n\rightarrow \infty} 1 \\
&\leq 1.
\end{align*}
The $=1$ possibility matches what we get from numerically evaluating $\dfrac{e^h-1}{h}$ for small $h$. Hence:
\begin{align*}
f'(x) &= e^x.
\end{align*}