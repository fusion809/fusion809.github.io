## Newton-Kantorovich method
When we have a nonlinear differential equation and we apply a finite difference method, finite element method, spectral element method or spectral method to solve it, we obtain a nonlinear system of equations. We could solve this using Newton's method, or alternatively we could first linearize our differential equation to avoid the need to use Newton's method. This linearization approach is called the Newton-Kantorovich method. 

Linearizing differential equations can be achieved by essentially using the first two terms (the constant term and linear term) of the differential equation's Taylor series. Specifically, we expand around our $n$th approximation to the solution to our differential equation. As an example, consider Equation \eqref{simppen}. We will later encounter this differential equation when we study the problem of the simple pendulum. We would define:
\begin{align*}
\theta_{n+1} &\def \theta_{n} + \Delta.
\end{align*}
Where $\Delta$ will be the subject of our linearized differential equation and $\theta_n$ is our $n$th approximation of $\theta$. Substituting this into Equation \eqref{simppen} and expanding the nonlinear term in terms of the first two terms of its Taylor series about $a=\theta_n$ yields:
\begin{align*}
\ddot{\theta}_n + \ddot{\Delta} &= -\dfrac{g}{l}\left[\cos{\theta_{n}} + \dfrac{d}{d\theta} \cos{\theta} \Big|_{\theta=\theta_n} \Delta\right] \\
&= -\dfrac{g}{l}\left[\cos{\theta_{n}} - \sin{\theta_n} \Delta\right].
\end{align*}
Expanding the brackets yields:
\begin{align*}
\ddot{\theta}_n + \ddot{\Delta} &= -\dfrac{g}{l}\cos{\theta_{n}} + \dfrac{g}{l}\sin{\theta_{n}}\Delta.
\end{align*}
Rearranging to make $\Delta$ and its derivatives appear exclusively on the left yields:
\begin{align*}
\ddot{\Delta} - \dfrac{g}{l}\sin{\theta_{n}}\Delta &= -\ddot{\theta}_n - \dfrac{g}{l}\cos{\theta_{n}}
\end{align*}
We will use the Chebyshev collocation method to solve this for $\Delta$. We will use a linear transformation of $x\in[-1,1]$ to $t\in [0,T]$ (where $T$ is the period of our problem). Specifically:
\begin{align*}
t &= \dfrac{T}{2}(x+1).
\end{align*}
\begin{align*}
\dfrac{d}{dt} &= \dfrac{dx}{dt}\dfrac{d}{dx} \\
&= \dfrac{2}{T}\dfrac{d}{dx} \\
\dfrac{d^2}{dt^2} &= \dfrac{2}{T}\dfrac{d}{dx}\left(\dfrac{2}{T}\dfrac{d}{dx}\right) \\
&= \dfrac{4}{T^2}\dfrac{d^2}{dx^2}.
\end{align*}
Hence $\mathbf{D}^2_t = \dfrac{4}{T^2}\mathbf{D}^2_x$. The matrix form of our differential equation for $\Delta$ is:
\begin{align*}
(\mathbf{D}^2_t - \mathbf{Diag}(\dfrac{g}{l}\sin{\boldsymbol{\theta}_n}))\boldsymbol{\Delta} &= -\mathbf{D}^2_t \boldsymbol{\theta}_n - \dfrac{g}{l}\cos{\boldsymbol{\theta}_n}.
\end{align*}
Say we had the initial conditions $\theta(0)=\dot{\theta}(0)=0$. Then our initial conditions for $\Delta$ would be:
\begin{align*}
\Delta(0) &= -\theta_n(0) \\
\dot{\Delta}(0) &= -\dot{\theta}_n(0).
\end{align*}
Why? Because then $\theta_{n+1}$ should automatically satisfy the initial conditions. An important question to answer is what should be our first guess as to the solution? In the Newton-Kantorovich method, the first guess matters a lot. A poor first guess can lead to the method failing to converge, which means we will not actually get a solution. We know, from our solution in the [Without air resistance](#without_air_resistance) section, that the simple pendulum under these initial conditions goes to a minimum angle of $-\pi$ and maximum angle of $0$. The curve looks roughly like a cosine wave, too. A decent first guess might be:
\begin{align*}
\theta(t) &= -\dfrac{\pi}{2}\left[1-\cos{\left(\dfrac{2\pi t}{T}\right)}\right].
\end{align*}
How would we determine $T$? We can use Equation \eqref{tsimppen}. Ignoring $\beta$ (which is a product of the indefinite nature of the integral), making our integral definite from $-\pi$ to $0$ and assuming $t$ must be positive gives:
\begin{align*}
t &= \int_{-\pi}^0 \sqrt{\dfrac{ml^2}{2(E-mgl\sin{\theta})}} d\theta
\end{align*}
This should be half our period, as a full period should take us back to $0$, but we cannot integrate from $0$ to $0$ as when the upper and lower bounds are the same, integrals return $0$. $\theta(0)=0$ and hence $V=mgl\sin{\theta}$ should also be zero at $t=0$. $\dot{\theta}(0)=0$ would also imply that $T=\dfrac{ml^2\dot{\theta}^2}{2}$ is zero. Hence the total energy of the system, $E$, is $0$. Hence:
\begin{align*}
t &= \int_{-\pi}^0 \sqrt{\dfrac{ml^2}{2(-mgl\sin{\theta})}} d\theta \\
&= \int_{-\pi}^0 \sqrt{\dfrac{l}{2(-g\sin{\theta})}} d\theta \\
&= \sqrt{\dfrac{l}{2g}} \int_{-\pi}^0 \dfrac{1}{\sqrt{-\sin{\theta}}} d\theta.
\end{align*}
Hence the period should be:
\begin{align*}
T &= 2 \sqrt{\dfrac{l}{2g}} \int_{-\pi}^0 \dfrac{1}{\sqrt{-\sin{\theta}}} d\theta \\
&= \sqrt{\dfrac{2l}{g}}\int_{-\pi}^0 \dfrac{1}{\sqrt{-\sin{\theta}}} d\theta.
\end{align*}
Let us replace $\theta$ with $-\theta$ (hence $d\theta$ becomes $-d\theta$) and change the limits of integration accordingly:
\begin{align*}
T &= \sqrt{\dfrac{2l}{g}}\int_{\pi}^{0} \dfrac{1}{\sqrt{\sin{\theta}}} \cdot -d\theta \\
&= -\sqrt{\dfrac{2l}{g}}\int_{\pi}^{0} \dfrac{1}{\sqrt{\sin{\theta}}} d\theta \\
&= \sqrt{\dfrac{2l}{g}}\int_0^{\pi} \dfrac{1}{\sqrt{\sin{\theta}}} d\theta.
\end{align*}
This cannot be exactly calculated, at least not in terms of standard functions, and instead needs to be approximated using numerical techniques such as Chebyshev-Gauss quadrature.

Code Listing \coderef{newtonkantorovich} displays the code we used to implement this solution on $t\in[0, T]$. 
\codelisting{newtonkantorovich}{Script for solving simple pendulum problem with the Newton-Kantorovich method.}{./code/newtonkantorovich}{fidello/code/newton-kantorovich.jl}
\output{./code/newtonkantorovich}
\figure{newtonkantorovichplot}{right}{600px}{/pendulum_theta.svg}{Newton-Kantorovich solution to the simple pendulum equation.}
