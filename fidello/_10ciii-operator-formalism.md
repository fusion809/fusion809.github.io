### Operator formalism
Another connection between what we have covered and quantum mechanics is in the operator formalism of quantum mechanics. In it, we represent the state of our physical system using a function called the wavefunction which is denoted as $\psi$, which can also thought of as a vector. We can calculate the wavefunction using Schrödinger's equation:

\begin{align}
i\hbar \dfrac{\partial \psi}{\partial t} &= \left(-\dfrac{\hbar^2}{2m}\Delta + V(\mathbf{x})\right)\psi.\label{Schrod}
\end{align}

$V(\mathbf{x})$ is the potential energy and $\Delta$ is the Laplacian which is essentially just $\dfrac{\partial^2}{\partial x^2} + \dfrac{\partial^2}{\partial y^2}+\dfrac{\partial^2}{\partial z^2}$. The right-hand side of Equation \eqref{Schrod} can also be represented by $\hat{H}\psi$ where $\hat{H}$ is the Hamiltonian operator and calculates, from the wavefunction, the total energy of our system. Another important link to classical mechanics that I have already alluded to is that Schrödinger's equation was derived using the Hamilton-Jacobi equation. Specifically, Schrödinger used the Hamilton-Jacobi equation to derive an action that he then extremized and out from that popped his equation. 

#### Example: simple harmonic oscillator in 1D
The simple harmonic oscillator in 1D has the potential energy:
\begin{align*}
V(x) &= \dfrac{k}{2}x^2.
\end{align*}
Hence the Schrödinger equation becomes:
\begin{align*}
i\hbar \dfrac{\partial \psi}{\partial t} &= \left(-\dfrac{\hbar^2}{2m}\dfrac{\partial^2}{\partial x^2} + \dfrac{k}{2}x^2\right)\psi.
\end{align*}
Using separation of variables with $\psi(x,t)=X(x)T(t)$, we obtain:
\begin{align*}
i\hbar X(x)\dot{T}(t) &= -\dfrac{\hbar^2}{2m} X''(x)T(t) + \dfrac{k}{2}x^2X(x)T(t).
\end{align*}
Dividing by $\psi$ yields:
\begin{align*}
\dfrac{i\hbar \dot{T}(t)}{T(t)} &= -\dfrac{\hbar^2X''(x)}{2mX(x)} + \dfrac{kx^2}{2}.
\end{align*}
On the left, we have an expression that depends exclusively on $t$ and on the right we have something that depends exclusively on $x$. Hence they both must equal a constant, we will call this $E$. Why $E$? Because in quantum mechanics, we are actually taught this should be the energy of our system. 

Hence our PDE becomes:
\begin{align*}
i\hbar \dot{T}(t) &= ET(t) \\
\implies T(t) &= e^{\frac{Et}{i\hbar}} \\
-\dfrac{\hbar^2}{2m} X''(x) + \dfrac{kx^2}{2}X(x) &= EX(x) \\
-\dfrac{\hbar^2}{2m} X''(x) + \left(\dfrac{kx^2}{2}-E\right)X(x) &= 0 \\
X''(x) -\dfrac{2m}{\hbar^2} \left(\dfrac{kx^2}{2}-E\right)X(x) &= 0.
\end{align*}
Technically, speaking there should be an arbitrary constant multiplying $T(t)$, but in quantum mechanics we choose $T(t)$ to have unit amplitude, that is $|T(t)|^2=1$. If we let $\omega = \sqrt{\frac{k}{m}}$, then our $X(x)$ equation becomes:
\begin{align*}
X''(x) -\dfrac{2m}{\hbar^2} \left(\dfrac{m \omega^2 x^2}{2}-E\right)X(x) &= 0.
\end{align*}
Let $\xi = \sqrt{\frac{m\omega}{\hbar}} x$, hence $x=\sqrt{\frac{\hbar}{m\omega}}\xi$ then:
\begin{align*}
x^2 &= \dfrac{\hbar}{m\omega}\xi^2 \\
\dfrac{d^2}{dx^2} &= \dfrac{m\omega}{\hbar} \dfrac{d^2}{d\xi^2} \\
\dfrac{m\omega}{\hbar} \dfrac{d^2 X(\xi)}{d\xi^2} - \dfrac{2m}{\hbar^2} \left( \dfrac{m \omega^2}{2} \dfrac{\hbar}{m\omega}\xi^2 - E\right)X(\xi) &= 0 \\
\dfrac{m\omega}{\hbar} \dfrac{d^2 X(\xi)}{d\xi^2} - \dfrac{2m}{\hbar^2} \left( \dfrac{\omega \hbar}{2}\xi^2 - E\right)X(\xi) &= 0 \\
\dfrac{d^2 X(\xi)}{d\xi^2} - \dfrac{\hbar}{m\omega} \cdot \dfrac{2m}{\hbar^2} \left( \dfrac{\omega \hbar}{2}\xi^2 - E\right)X(\xi) &= 0 \\
\dfrac{d^2 X(\xi)}{d\xi^2} - \dfrac{2}{\omega\hbar} \left( \dfrac{\omega \hbar}{2}\xi^2 - E\right)X(\xi) &= 0 \\
\dfrac{d^2 X(\xi)}{d\xi^2} - \dfrac{2}{\omega\hbar} \left( \dfrac{\omega \hbar}{2}\xi^2 - E\right)X(\xi) &= 0 \\
\dfrac{d^2 X(\xi)}{d\xi^2} - \xi^2X(\xi) + \dfrac{2}{\omega \hbar}EX(\xi) &= 0.
\end{align*}
Let $\lambda = \dfrac{2}{\omega \hbar} E$.
\begin{align*}
\dfrac{d^2 X(\xi)}{d\xi^2} - (\xi^2 - \lambda)X(\xi) &= 0.
\end{align*}
As $\xi \rightarrow \infty$, our ODE becomes well approximated by:
\begin{align*}
\dfrac{d^2 X(\xi)}{d\xi^2} - \xi^2 X(\xi) &= 0.
\end{align*}
Would $X=e^{-\frac{\xi^2}{2}}$ well approximate this?
\begin{align*}
\dfrac{d}{d\xi} \left(-\xi e^{-\frac{\xi^2}{2}}\right) - \xi^2 e^{-\frac{\xi^2}{2}} &= 0 \\
\dfrac{d}{d\xi} \left(-\xi e^{-\frac{\xi^2}{2}}\right) - \xi^2 e^{-\frac{\xi^2}{2}} &= 0 \\
-e^{-\frac{\xi^2}{2}} + \xi^2 e^{-\frac{\xi^2}{2}} - \xi^2 e^{-\frac{\xi^2}{2}} &= 0 \\
-e^{-\frac{\xi^2}{2}} &= 0.
\end{align*}
Well, if $\xi$ is large, the left-hand side is well approximated by zero. To account for $X(\xi)$'s behaviour for smaller $\xi$, let us suppose that $X(\xi)=H(\xi)e^{-\frac{\xi^2}{2}}$ where $H(\xi)$ is a function intend to solve for. Then our ODE for $X$ becomes:
\begin{align*}
\dfrac{d}{d\xi} \left(H'(\xi)e^{-\frac{\xi^2}{2}}-H(\xi)\xi e^{-\frac{\xi^2}{2}}\right) - (\xi^2-\lambda)H(\xi)e^{-\frac{\xi^2}{2}} &= 0 \\
H''(\xi) e^{-\frac{\xi^2}{2}} - \xi H'(\xi)e^{-\frac{\xi^2}{2}} - H'(\xi) \xi e^{-\frac{\xi^2}{2}} - H(\xi)e^{-\frac{\xi^2}{2}} + \xi^2 H(\xi)e^{-\frac{\xi^2}{2}} - (\xi^2-\lambda)H(\xi)e^{-\frac{\xi^2}{2}} &= 0.
\end{align*}
Mutliplying by $e^{\frac{\xi^2}{2}}$:
\begin{align*}
H''(\xi) - \xi H'(\xi) - H'(\xi) \xi - H(\xi) + \xi^2 H(\xi)  - (\xi^2-\lambda)H(\xi) &= 0.
H''(\xi) - 2\xi H'(\xi) + (\lambda-1)H(\xi) &= 0.
\end{align*}
Interestingly, this is the physicists' form of the Hermite differential equation, where $\lambda - 1 = 2n$ for $n \in \mathbb{N}$. Hence $\lambda_n = 2n+1$ and $H(\xi)$ is $C_{2,n} H_n(\xi)$ ($C_{2,n}$ is just a constant). Hence:
\begin{align*}
X_n(\xi) &= C_{2,n} H_n(\xi) e^{-\frac{\xi^2}{2}} \\
X_n(x) &= C_{2,n} H_n\left(\sqrt{\dfrac{m\omega}{\hbar}} x\right) e^{-\frac{m\omega x^2}{2\hbar}} \\
E_n &= \dfrac{\hbar \omega}{2} (2n+1) \\
&= \hbar \omega \left(n+\dfrac{1}{2}\right).
\end{align*}
We choose $C_{2,n}$ to normalize $X_n$, that is to ensure that $\int_{-\infty}^{\infty} X_n(x)^2 dx = 1$. Why? Well, $|\psi(x,t)|^2$ in quantum mechanics represents the probability amplitude of our particle. So if integrated over all space it should return 1. $|T(t)|^2=1$ by its very nature as a complex exponential, hence we only need to worry about normalizing $X_n$. Hermite polynomials have the quality:
\begin{align*}
\int_{-\infty}^{\infty} H_n(x)^2 e^{-x^2} dx &= 2^n n!\sqrt{\pi}.
\end{align*}
Hence $\langle X_n | X_n \rangle = 1$ becomes:
\begin{align*}
C_{2,n}^2 \int_{-\infty}^{\infty} H_n\left(\sqrt{\dfrac{m\omega}{\hbar}} x\right)^2 e^{-\frac{m\omega x^2}{\hbar}} dx &= 1 \\
\int_{-\infty}^{\infty} H_n\left(\sqrt{\dfrac{m\omega}{\hbar}} x\right)^2 e^{-\frac{m\omega x^2}{\hbar}} dx &= \dfrac{1}{C_{2,n}^2}.
\end{align*}
Using $\xi = \sqrt{\frac{m\omega}{\hbar}} x$ and $dx=\sqrt{\frac{\hbar}{m\omega}}d\xi$. Hence:
\begin{align*}
\int_{-\infty}^{\infty} H_n(\xi)^2 e^{-\xi^2} \sqrt{\frac{\hbar}{m\omega}} d\xi &= \dfrac{1}{C_{2,n}^2} \\
\sqrt{\frac{\hbar}{m\omega}} \int_{-\infty}^{\infty} H_n(\xi)^2 e^{-\xi^2} d\xi &= \dfrac{1}{C_{2,n}^2} \\
\sqrt{\frac{\hbar}{m\omega}} 2^n n!\sqrt{\pi} &= \dfrac{1}{C_{2,n}^2} \\
\sqrt{\frac{\hbar \pi}{m\omega}} 2^n n! &= \dfrac{1}{C_{2,n}^2} \\
C_{2,n}^2 &= \sqrt{\dfrac{m\omega}{\hbar \pi}} \dfrac{1}{2^n n!} \\
C_{2,n} &= \sqrt[4]{\dfrac{m\omega}{\hbar \pi}} \dfrac{1}{2^{\frac{n}{2}} \sqrt{n!}}.
\end{align*}
Hence:
\begin{align*}
\psi_n(x,t) &= X_n(t) T_n(t) \\
&= \sqrt[4]{\dfrac{m\omega}{\hbar \pi}} \dfrac{1}{2^{\frac{n}{2}} \sqrt{n!}} H_n\left(\sqrt{\dfrac{m\omega}{\hbar}} x\right) e^{-\frac{m\omega x^2}{2\hbar}} e^{-i\frac{\hbar \omega \left(n+\frac{1}{2}\right) t}{\hbar}} \\
&= \sqrt[4]{\dfrac{m\omega}{\hbar \pi}} \dfrac{1}{2^{\frac{n}{2}} \sqrt{n!}} H_n\left(\sqrt{\dfrac{m\omega}{\hbar}} x\right) e^{-\frac{m\omega x^2}{2\hbar}} e^{-i\omega \left(n+\frac{1}{2}\right) t}.
\end{align*}