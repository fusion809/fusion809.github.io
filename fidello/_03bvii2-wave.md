#### Example: wave equation in 3D
\begin{align}
\Delta u &= \dfrac{1}{c^2} \dfrac{\partial^2 u}{\partial t^2} \label{wave}\\
u(0,y,z,t) &= u(L_x,y,z,t) &&= 0 \label{boundx}\\
u(x,0,z,t) &= u(x,L_y,z,t) &&= 0 \label{boundy}\\
u(x,y,0,t) &= u(x,y,L_z,t) &&= 0 \label{boundz}\\
u(x,y,z,0) &= f(x, y, z) \label{boundu}\\
\dot{u}(x,y,z,0) &= g(x,y,z). \label{boundudot}
\end{align}
Equation \eqref{wave} can be solved using $u(x,y,z,t)=X(x)Y(y)Z(z)T(t)$. Hence Equation \eqref{wave} becomes:
\begin{align*}
X''(x)Y(y)Z(z)T(t) + X(x)Y''(y)Z(z)T(t) + X(x)Y(y)Z''(z)T(t) &= \dfrac{1}{c^2} X(x)Y(y)Z(z)\ddot{T}(t).
\end{align*}
Dividing by $u(x,y,z,t)$ gives:
\begin{align*}
\dfrac{X''(x)}{X(x)} + \dfrac{Y''(y)}{Y(y)} + \dfrac{Z''(z)}{Z(z)} &= \dfrac{1}{c^2} \dfrac{\ddot{T}(t)}{T(t)}.
\end{align*}
The left-hand side depends on $x$, $y$ and $z$ whereas the right-hand side depends on $t$. Hence we can equate both sides to a constant $-\Lambda$. This also implies that $\dfrac{X''}{X}$, $\dfrac{Y''}{Y}$ and $\dfrac{Z''}{Z}$ must equal a constant that adds to $-\Lambda$. Let these constants be called $-\lambda_x$, $-\lambda_y$ and $-\lambda_z$ respectively:
\begin{align*}
\dfrac{X''(x)}{X(x)} &= -\lambda_x \\
\dfrac{Y''(y)}{Y(y)} &= -\lambda_y \\
\dfrac{Z''(z)}{Z(z)} &= -\lambda_z \\
\dfrac{1}{c^2}\dfrac{\ddot{T}(t)}{T(t)} &= -\Lambda.
\end{align*}
Hence we have the $X$ ODE:
\begin{align*}
X''(x) + \lambda_x X(x) &= 0 \\
X(0) &= 0 \\
X(L_x) &= 0. 
\end{align*}
Hence:
\begin{align*}
X(x) &= C_1 \sin{\left(\sqrt{\lambda_x}x\right)}.
\end{align*}
There are no cosine terms because of the $X(0)=0$ condition. As for $X(L_x)=0$ it implies:
\begin{align*}
\sin{\left(\sqrt{\lambda_x}L_x\right)} &= 0 \\
\implies \sqrt{\lambda_x}L_x &= n_x \pi \\
\lambda_{n_x} &= \dfrac{n_x^2\pi^2}{L_x^2} \\
X_{n_x}(x) &= C_{1,n_x} \sin{\left(\dfrac{n_x \pi x}{L_x}\right)}.
\end{align*}
Due to the symmetry in our problem, we know that:
\begin{align*}
\lambda_{n_y} &= \dfrac{n_y^2\pi^2}{L_y^2} \\
Y_{n_y}(y) &= C_{1,n_y} \sin{\left(\dfrac{n_y \pi y}{L_y}\right)} \\
\lambda_{n_z} &= \dfrac{n_z^2 \pi^2}{L_z^2} \\
Z_{n_z}(z) &= C_{1,n_z} \sin{\left(\dfrac{n_z \pi z}{L_z}\right)}.
\end{align*}
As for out $T(t)$ equation, it is:
\begin{align*}
\ddot{T}(t) + \dfrac{\dfrac{n_x^2 \pi^2}{L_x^2}+\dfrac{n_y^2 \pi^2}{L_y^2}+\dfrac{n_z^2 \pi^2}{L_z^2}}{c^2} T(t) &= 0 \\
T_n(t) &= C_{1,n} \sin{\left(\sqrt{\dfrac{\dfrac{n_x^2 \pi^2}{L_x^2}+\dfrac{n_y^2 \pi^2}{L_y^2}+\dfrac{n_z^2 \pi^2}{L_z^2}}{c^2}}t\right)} + C_{2,n} \cos{\left(\sqrt{\dfrac{\dfrac{n_x^2 \pi^2}{L_x^2}+\dfrac{n_y^2 \pi^2}{L_y^2}+\dfrac{n_z^2 \pi^2}{L_z^2}}{c^2}}t\right)} \\
&= C_{1,n} \sin{\left(\dfrac{\pi t}{c}\sqrt{\dfrac{n_x^2}{L_x^2}+\dfrac{n_y^2}{L_y^2}+\dfrac{n_z^2}{L_z^2}}\right)} + C_{2,n} \cos{\left(\dfrac{\pi t}{c}\sqrt{\dfrac{n_x^2}{L_x^2}+\dfrac{n_y^2}{L_y^2}+\dfrac{n_z^2}{L_z^2}}\right)}.
\end{align*}
Hence $u_n(x,y,z,t)$ is:
\begin{align*}
u_n(x,y,z,t) &= X_{n_x}(x)Y_{n_y}(y)Z_{n_z}(z)T_{n}(t) \\
&= C_{1,n} \sin{\left(\dfrac{n_x \pi x}{L_x}\right)}\sin{\left(\dfrac{n_y \pi y}{L_y}\right)}\sin{\left(\dfrac{n_z \pi z}{L_z}\right)} \sin{\left(\dfrac{\pi t}{c}\sqrt{\dfrac{n_x^2}{L_x^2}+\dfrac{n_y^2}{L_y^2}+\dfrac{n_z^2}{L_z^2}}\right)} + C_{2,n}\sin{\left(\dfrac{n_x \pi x}{L_x}\right)}\sin{\left(\dfrac{n_y \pi y}{L_y}\right)}\sin{\left(\dfrac{n_z \pi z}{L_z}\right)} \cos{\left(\dfrac{\pi t}{c}\sqrt{\dfrac{n_x^2}{L_x^2}+\dfrac{n_y^2}{L_y^2}+\dfrac{n_z^2}{L_z^2}}\right)}.
\end{align*}
And $u(x,y,z,t)$ is:
\begin{align*}
u(x,y,z,t) &= \sum_{n_x=1}^{\infty} \sum_{n_y=1}^{\infty} \sum_{n_z=1}^{\infty} C_{1,n} \sin{\left(\dfrac{n_x \pi x}{L_x}\right)}\sin{\left(\dfrac{n_y \pi y}{L_y}\right)}\sin{\left(\dfrac{n_z \pi z}{L_z}\right)} \sin{\left(\dfrac{\pi t}{c}\sqrt{\dfrac{n_x^2}{L_x^2}+\dfrac{n_y^2}{L_y^2}+\dfrac{n_z^2}{L_z^2}}\right)} + C_{2,n}\sin{\left(\dfrac{n_x \pi x}{L_x}\right)}\sin{\left(\dfrac{n_y \pi y}{L_y}\right)}\sin{\left(\dfrac{n_z \pi z}{L_z}\right)} \cos{\left(\dfrac{\pi t}{c}\sqrt{\dfrac{n_x^2}{L_x^2}+\dfrac{n_y^2}{L_y^2}+\dfrac{n_z^2}{L_z^2}}\right)}.
\end{align*}
Using our initial conditions, we get:
\begin{align*}
\sum_{n_x=1}^{\infty} \sum_{n_y=1}^{\infty} \sum_{n_z=1}^{\infty} C_{2,n}\sin{\left(\dfrac{n_x \pi x}{L_x}\right)}\sin{\left(\dfrac{n_y \pi y}{L_y}\right)}\sin{\left(\dfrac{n_z \pi z}{L_z}\right)} &= f(x,y,z).
\end{align*}
If we take the inner product between the $\sin$ functions in $X_{n_x}$, $Y_{n_y}$ and $Z_{n_z}$, we should get our $C_{2,n}$ coefficients. Hence:
\begin{align*}
C_{2,n} &= \dfrac{8}{L_xL_yL_z} \int_0^{L_x}\int_0^{L_y}\int_0^{L_z} f(x,y,z) \sin{\left(\dfrac{n_x \pi x}{L_x}\right)}\sin{\left(\dfrac{n_y \pi y}{L_y}\right)}\sin{\left(\dfrac{n_z \pi z}{L_z}\right)} dx dy dz.
\end{align*}
As for $\dot{u}(x,y,z,0)$:
\begin{align*}
\dot{u}(x,y,z,0) &= \sum_{n_x=1}^{\infty} \sum_{n_y=1}^{\infty} \sum_{n_z=1}^{\infty} C_{1,n}\dfrac{\pi}{c}\sqrt{\dfrac{n_x^2}{L_x^2}+\dfrac{n_y^2}{L_y^2}+\dfrac{n_z^2}{L_z^2}} \sin{\left(\dfrac{n_x \pi x}{L_x}\right)}\sin{\left(\dfrac{n_y \pi y}{L_y}\right)}\sin{\left(\dfrac{n_z \pi z}{L_z}\right)} \\
&= g(x,y,z).
\end{align*}
Hence:
\begin{align*}
C_{1,n} &= \dfrac{8c}{L_xL_yL_z \pi\sqrt{\dfrac{n_x^2}{L_x^2}+\dfrac{n_y^2}{L_y^2}+\dfrac{n_z^2}{L_z^2}}} \int_0^{L_x}\int_0^{L_y}\int_0^{L_z} g(x,y,z) \sin{\left(\dfrac{n_x \pi x}{L_x}\right)}\sin{\left(\dfrac{n_y \pi y}{L_y}\right)}\sin{\left(\dfrac{n_z \pi z}{L_z}\right)} dx dy dz.
\end{align*}