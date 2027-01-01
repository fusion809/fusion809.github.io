# Continuity, analyticity and singularities
A function $f(z)$ is said to be continuous at $z=z_0$ if $l=f(z_0)$ is defined and:
\begin{align*}
l &= \lim_{z\rightarrow z_0} f(z)
\end{align*}
\cite{spiegel_schaum_2009a}{47}.

## Analytical functions
A function is analytical at a point $z_0$ if its complex derivative is defined both at $z_0$ and at every point in the neighbourhood of $z_0$ \cite{churchill_complex_1960}{40}. A neighbourhood is defined as a disc $|z-z_0|\lt r$ where $r \in \mathbb{R}^+$ \cite{churchill_complex_1960}{16}. This inequality does not need to be satisfied for all possible values of $r$, just some. You can imagine $|z-z_0| \lt r$ as a circle centred at $z=z_0$. A function is analytical within a domain if its complex derivative is defined at every point in that domain \cite{churchill_complex_1960}{40}. 

The term **holomorphic** is often used as a synonym for analytical \cite{spiegel_schaum_2009a}{77}. Some authors do distinguish between the two terms, such as by saying that holomorphic refers to functions that are analytical on certain classes of domains \cite{churchill_complex_1960}{40}. **Antiholomorphic** can be used to refer to functions that are analytical with respect to $z^{*}$. That is, they are functions for which $\dfrac{df}{dz^{*}}$ is defined at $z_0$ and in a neighbour of points around $z_0$ or in a specified domain. 

## Branch points
Consider $f(z)=z^{1/2}$ then if we right $z$ in polar coordinates as $z=re^{i\theta}$, then:
\begin{align*}
f(z) &= \sqrt{r} e^{\frac{i\theta}{2}}.
\end{align*}
If we increase $\theta$ by $2\pi$, this should return us to the same point in the complex plane, which should mean that $f(z)$ should return to its original value. Substituting this into $f(z)$ yields:
\begin{align*}
f(z) &= \sqrt{r} e^{\frac{i(\theta+2\pi)}{2}} \\
&= \sqrt{r} e^{\frac{i\theta}{2}} e^{i\pi} \\
&= \sqrt{r} e^{\frac{i\theta}{2}} (-1) \\
&= -\sqrt{r} e^{\frac{i\theta}{2}}.
\end{align*}
Which we can see is not the same as $f(z)$. So we are in a bit of a pickle, are we not? After all, this implies that $f(z)$ is not single-valued and a function, by definition, needs to be single-valued, otherwise it is a mere relation. Interestingly, if we add $4\pi$ to $\theta$ we do in fact get back our original value of $f(z)$. Due to this, we say that $0 \leq \theta < 2\pi$ represents one branch of our function and that $2\pi \leq \theta \leq 4\pi$ represents another branch \cite{spiegel_schaum_2009a}{45}. We end up picking an arbitrary line starting at $O$, the origin, and ending at infinity in any direction (e.g. it could be on the positive $x$ axis and end at $x=\infty$) and call this the branch cut or branch line of our function \cite{spiegel_schaum_2009a}{45-46}. $O$, in turn, is the branch point of our function \cite{spiegel_schaum_2009a}{46}. 

## Singularities
Singularities, which are points where our function is not analytic (typically because they are undefined), can be classified as \cite{spiegel_schaum_2009a}{81-82}:
* Isolated vs non-isolated singularities. Isolated singularities are singularities where we can find some value $\delta>0$ for which the circle $|z-z_0|=\delta$ does not include any other singularities. Otherwise we call these singularities non-isolated. 
* Removable singularities. These are isolated singularities, for which we can use the limit to define $f(z)$ even though directly substitution fails. An example is $f(z)=\dfrac{\sin{z}}{z}$ at $z=0$. As direct substitution yields $\dfrac{\sin{0}}{0}$ which is undefined as it is of the indeterminate form $\frac{0}{0}$. If you take the limit of $f(z)$ as $z$ approaches zero, however, you do get the finite value of $1$.
* Branch points are also considered non-isolated singularities. 
* Poles. These are isolated singularities (say at point $z_0$) for which, for some positive integer $n$ which we call the order of the pole \cite{spiegel_schaum_2009a}{81}:
\begin{align*}
\lim_{z\rightarrow z_0} (z-z_0)^n f(z) = A,\hspace{1cm} 0 < |A| < \infty.
\end{align*}
* Essential singularities. These are isolated singularities which are not poles nor removeable. 

### Example: find and categorize singularities in $f(z)=\dfrac{1-\cos{z}}{z^2(z^2+1)}$.
We can first see that $f(z)$ is undefined at $z=0,\pm i$. It is only undefined at these regions and these are not branch points, consequently these singularities should be isolated. Next, we will replace $\cos{z}$ with its Maclaurin series:
\begin{align*}
\cos{z} -1 &= \sum_{n=0}^{\infty} \dfrac{(-1)^n z^{2n}}{(2n)!} - 1 \\
&= \sum_{n=1}^{\infty} \dfrac{(-1)^n z^{2n}}{(2n)!}.
\end{align*}
Hence:
\begin{align*}
\dfrac{1-\cos{z}}{z^2} &= \sum_{n=1}^{\infty} \dfrac{(-1)^n z^{2n-2}}{(2n)!} \\
&= \sum_{n=0}^{\infty} \dfrac{(-1)^{n+1} z^{2n}}{(2n+2)!} \\
&= -\sum_{n=0}^{\infty} \dfrac{(-1)^{n} z^{2n}}{(2n+2)!}.
\end{align*}
Which means we have essentially removed the singularity at $z=0$, making it a removable singularity. As for the $z^2+1$ denominator factor, it adds simple poles (pole of order 1) at $z=\pm i$. It is a pole of order one as $\dfrac{z - (\pm i)}{z^2+1}=\dfrac{1}{z + (\pm i)}$ which is not singular at $z=\pm i$. 

### Example: find and categorize singularities in $f(z)=e^{\frac{1}{z}}\ln{(z+1)}$
We can immediately see that $z=0$ and $z=-1$ will be singularities. These are not removeable singularities as the limit is equally undefined. $z=0$ should be an isolated singularity as it is not a branch point nor are there singularities that are in its immediate vicinity. $z=-1$ is a branch point, however, as when you take the natural logarithm of a negative number you get a complex number with both a real and imaginary part. 

To see this, remember that we can write a complex number as $z=le^{i\theta}$. Taking the natural logarithm of this, we get $\ln{l}+i\theta$ where $l>0$ and $\theta\in\mathbb{R}$. If $\theta=\pi$, $z$ will be a negative real number. An important issue to note, however, is that $\theta$ is an angle and as such adding an integer multiple of $2\pi$ to it will make no difference to $z$'s position in the complex plane. This is why $z=-1$ represents a branch point, because when $z<-1$, $f(z)$ goes from being a single-valued function to potentially having multiple values. 