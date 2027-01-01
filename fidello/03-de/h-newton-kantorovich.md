@def hassim=false;
@def title="Newton-Kantorovich method — Differential equations — Fidello"
@def mintoclevel=1

When we have a nonlinear differential equation and we apply the finite difference method, finite element method, spectral element method or spectral method to fully discretize it, we obtain a nonlinear system of algebraic equations. Sometimes these systems might be integratable using a leap-frog mechanism such as we saw for the heat equation when we applied the second-orer finite difference method. Likewise, sometimes we can avoid this issue by only discretizing our problem in space. Which may leave us with an ODE system in time that we can integrate using initial value problem integration schemes like RKF45. 

If, however, we are stuck with a nonlinear system of algebraic equations to solve, we could solve this using Newton's method, or alternatively we could first linearize our differential equation to avoid the need to use Newton's method. This linearization approach is called the Newton-Kantorovich method \cite{boyd_chebyshev_2000}{527}. 

Linearizing differential equations can be achieved by essentially using the first two terms (the constant term and linear term) of the differential equation's Taylor series \cite{boyd_chebyshev_2000}{527}. Specifically, we expand around our $n$th approximation to the solution to our differential equation. As an example, consider Equation \eqref{simppen}. We will later encounter this differential equation when we study the problem of the simple pendulum. We would define:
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
Hence:
\begin{align*}
dt &= \dfrac{dt}{dx} dx \\
&= \dfrac{T}{2} dx.\\
\dfrac{d}{dt} &= \dfrac{1}{\dfrac{T}{2}}\dfrac{d}{dx} \\
&= \dfrac{2}{T}\dfrac{d}{dx} \\
\dfrac{d^2}{dt^2} &= \dfrac{2}{T}\dfrac{d}{dx}\left(\dfrac{2}{T}\dfrac{d}{dx}\right) \\
&= \dfrac{4}{T^2}\dfrac{d^2}{dx^2}.
\end{align*}
Hence $\mathbf{D}^2_t = \dfrac{4}{T^2}\mathbf{D}^2_x$. The matrix form of our differential equation for $\Delta$ is:
\begin{align*}
\left[\mathbf{D}^2_t - \mathbf{Diag}\left(\dfrac{g}{l}\sin{\boldsymbol{\theta}_n}\right)\right]\boldsymbol{\Delta} &= -\mathbf{D}^2_t \boldsymbol{\theta}_n - \dfrac{g}{l}\cos{\boldsymbol{\theta}_n}.
\end{align*}
Say we had the initial conditions $\theta(0)=\dot{\theta}(0)=0$. Then our initial conditions for $\Delta$ would be:
\begin{align*}
\Delta(0) &= -\theta_n(0) \\
\dot{\Delta}(0) &= -\dot{\theta}_n(0).
\end{align*}
Why? Because then $\theta_{n+1}$ should automatically satisfy the initial conditions. An important question to answer is what should be our first guess as to the solution? In the Newton-Kantorovich method, the first guess matters a lot. A poor first guess can lead to the method failing to converge, which means we will not actually get a solution. We know, from our solution in the [Without air resistance](/fidello/04-lagrangian/f-single-pendulum/#without_air_resistance) section, that the simple pendulum under these initial conditions goes to a minimum angle of $-\pi$ and maximum angle of $0$. The curve looks roughly like a cosine wave, too. A decent first guess might be:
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
If we substitute in $\theta=\cos^{-1}{x}$, we get:
\begin{align*}
\sin{\theta} &= \sqrt{1-x^2} \\
\therefore \sqrt{\sin{\theta}} &= (1-x^2)^{1/4} \\
\dfrac{1}{\sqrt{\sin{\theta}}} &= (1-x^2)^{-1/4} \\
d\theta &= -\dfrac{dx}{\sqrt{1-x^2}}.
\end{align*}
As for our bounds becomes $x=1$ to $x=-1$ (as $\cos{0}=1$ and $\cos{\pi}=-1$). Hence $T$ becomes:
\begin{align*}
T &= \sqrt{\dfrac{2l}{g}}\int_1^{-1} -(1-x^2)^{-1/4}\dfrac{dx}{\sqrt{1-x^2}} \\
&= -\sqrt{\dfrac{2l}{g}}\int_1^{-1} (1-x^2)^{-3/4} dx \\
&= \sqrt{\dfrac{2l}{g}} \int_{-1}^1 (1-x^2)^{-3/4} dx.
\end{align*}
Our integrand is symmetric about $x=0$, so:
\begin{align*}
T &= 2\sqrt{\dfrac{2l}{g}} \int_{0}^1 (1-x^2)^{-3/4} dx.
\end{align*}
Let $\xi=x^2$ then $d\xi = 2xdx$. Which means $0 \leq \xi \leq 1$. Hence:
\begin{align*}
dx &=\dfrac{1}{2x}d\xi \\
&= \dfrac{1}{2\sqrt{\xi}} d\xi \\
&= \dfrac{1}{2} \xi^{-1/2} d\xi \\
(1-x^2)^{-3/4} &= (1-\xi)^{-3/4}.
\end{align*}
Hence $T$ becomes:
\begin{align*}
T &= 2\sqrt{\dfrac{2l}{g}} \int_{0}^1 \dfrac{1}{2} \xi^{-1/2} (1-\xi)^{-3/4} d\xi.
\end{align*}
The beta function is defined as:
\begin{align*}
B(\alpha, \beta) &= \int_0^1 \xi^{\alpha-1} (1-\xi)^{\beta-1} d\xi
\end{align*}
\cite{spiegel_schaum_2009a}{322}. It is also related to the gamma function (which extends the factorial function to all positive real numbers \cite{spiegel_schaum_2009a}{322}):
\begin{align*}
B(\alpha, \beta) &= \dfrac{\Gamma(\alpha)\Gamma(\beta)}{\Gamma(\alpha+\beta)}
\end{align*}
\cite{spiegel_schaum_2009a}{323}. Hence $T$ becomes:
\begin{align*}
T &= \sqrt{\dfrac{2l}{g}} B\left(\dfrac{1}{2}, \dfrac{1}{4}\right) \\
&= \sqrt{\dfrac{2l}{g}} \dfrac{\Gamma(\frac{1}{2})\Gamma(\frac{1}{4})}{\Gamma(\frac{3}{4})}.
\end{align*}
$\Gamma(\frac{1}{2})=\sqrt{\pi}$ \cite{spiegel_schaum_2009a}{322}. $\Gamma(\frac{1}{4})$ cannot be expressed so succintly, but $\Gamma(z)\Gamma(1-z)=\dfrac{\pi}{\sin{(z\pi)}}$ \cite{spiegel_schaum_2009a}{337}. If $z=\dfrac{1}{4}$, we get:
\begin{align*}
\Gamma\left(\dfrac{1}{4}\right)\Gamma\left(\dfrac{3}{4}\right) &=\dfrac{\pi}{\sin{\frac{\pi}{4}}} \\
&= \sqrt{2}\pi \\
\Gamma\left(\dfrac{3}{4}\right) &= \dfrac{\sqrt{2}\pi}{\Gamma\left(\frac{1}{4}\right)}.
\end{align*}
Hence:
\begin{align*}
T &= \sqrt{\dfrac{2l}{g}}\dfrac{\sqrt{\pi}\Gamma(\frac{1}{4})}{\dfrac{\sqrt{2}\pi}{\Gamma\left(\frac{1}{4}\right)}} \\
&= \sqrt{\dfrac{l}{g\pi}} \Gamma\left(\dfrac{1}{4}\right)^2.
\end{align*}

Code Listing \coderef{newtonkantorovich} displays the code we used to implement this solution on $t\in[0, T]$. 
\codelisting{newtonkantorovich}{Script for solving simple pendulum problem with the Newton-Kantorovich method.}{./code/newtonkantorovich}{fidello/code/newton-kantorovich.jl}
\output{./code/newtonkantorovich}
\figure{newtonkantorovichplot}{right}{600px}{/pendulum_theta.svg}{Newton-Kantorovich solution to the simple pendulum equation.}

In this example, we used our knowledge of the problem to determine a viable initial guess. We often do not have this luxury and in this event, we will need to rely on another method. When we have an initial value problem like we did in this case, we can use a method such as Runge-Kutta fourth-order method to provide this initial guess. Alternatively, if we do not have initial conditions but instead have boundary or other conditions, we can try to approximate the corresponding initial conditions and then apply these initial value problem solving methods to get our initial guess. Sometimes we can get away with using a solution to our differential equation that is based on its Taylor series (e.g. Equation \eqref{MaclaurinSimpPen} for the simple pendulum) as our initial guess. 
