@def hassim=false;
@def title="Maclaurin and Taylor series — Prerequisite mathematics — Fidello"
@def mintoclevel=1

If we have a function $f(x)$, it is usually possible to write an infinite sum (or series) that equals $f(x)$ using $f(x)$'s derivatives. Namely:

\begin{align}
f(x) &= \sum_{n=0}^{\infty} \dfrac{d^n f}{dx^n}\Big|_{x=a} \dfrac{(x-a)^n}{n!} \label{Taylor} \\
&= f(a) + \sum_{n=1}^{\infty}\dfrac{d^n f}{dx^n}\Big|_{x=a} \dfrac{(x-a)^n}{n!} \label{Taylorfirstterm}. \\
\end{align}

Where we are using $\dfrac{d^n f}{dx^n}\Big|_{x=a}$ to denote the $n$th derivative of $f(x)$ evaluated at $x=a$ and $n!$ denotes the factorial of $n$. If you are unfamiliar, well $n!=n\times (n-1) \times (n-2) \times(n-3) \times ... \times 1$. For instance, $5!=5\times 4 \times 3 \times 2 \times 1=120$. As for $0!$ it is equal to 1. As for $a$ it is an arbitrary number we get to choose. Equation \eqref{Taylor} is known as the Taylor series of $f(x)$. If we truncate our Taylor series at some $n$ value, we will get an $n$th-order approximation for our function that is called a Taylor polynomial. For instance, if the maximum $n$ value we substitute in is $5$, we will get a fifth-order approximation to our function. Keep in mind that our $n$th-order approximation includes the $n$th derivative of our function evaluated at $x=a$.

If $a=0$, then we get the Maclaurin series:
\begin{align}
f(x) &= \sum_{n=0}^{\infty} \dfrac{d^n f}{dx^n}\Big|_{x=0} \dfrac{x^n}{n!} \label{Maclaurin} \\
&= f(0) + \sum_{n=1}^{\infty} \dfrac{d^n f}{dx^n}\Big|_{x=0} \dfrac{x^n}{n!}. \label{Maclaurinfirstterm}
\end{align}

Why do these equations hold? Well, try taking the $n$th derivative of Equations \eqref{Taylor} and \eqref{Maclaurin} and substituting in $x=a$ and $x=0$, respectively. You will find that you get $\dfrac{d^n f}{dx^n}\Big|_{x=a}$ and $\dfrac{d^n f}{dx^n}\Big|_{x=0}$, respectively. Consequently, our series matches our original function in its $n$th derivative for $n\in \mathbb{Z}^{+}$. Likewise, if you substitute in $x=a$ and $x=0$ into the Taylor and Maclaurin series, respectively, you should get $f(a)$ and $f(0)$, respectively. So we see that this is like a polynomial of infinite order that matches our original function for its value and derivatives value at one point. It turns out that this means it contains enough information to match our original function at other points, too.

There are exceptions where Taylor series do not accurately compute the function they pertain to. For instance, points where the function is undefined can mess things up. As an example, $\ln{(x+1)}$'s Maclaurin series will only approximate $f(x)$ well for $-1 < x \leq 1$ as at $x=-1$ the function is undefined. Beyond these points, it will fail to converge (meaning it will not equal some finite number as terms for higher $n$ will not get rapidly smaller as $n$ gets bigger).

\toc
\includemd{fidello/02-prereq/c-taylor/i-examples.md}
\includemd{fidello/02-prereq/c-taylor/i1-ex.md}
\includemd{fidello/02-prereq/c-taylor/i2-cosx.md}
\includemd{fidello/02-prereq/c-taylor/i3-lnx+1.md}
\includemd{fidello/02-prereq/c-taylor/ii-conclusion.md}

---

← [Single-variable calculus](/fidello/02-prereq/b-singvar-calc/) | [Prerequisite mathematics](/fidello/02-prereq/) | [Complex numbers](/fidello/02-prereq/d-complex/) →
