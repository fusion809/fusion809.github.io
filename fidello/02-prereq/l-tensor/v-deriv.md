# Covariant derivative
Ordinary partial derivatives ($\partial_{a}$) do not generally transform as tensors. To overcome this issue we define the covariant derivative, which is denoted either as $\nabla_a$ where $x^a$ are the variables we are differentiating with respect to, or as $, a$ in the subscript of our tensor \cite{kay_schaums_1988}{71, 72}. e.g. $T_{a, b}$ denotes the vector $T_a$'s covariant derivative with respect to $x^b$ \cite{kay_schaums_1988}{71, 72}. Covariant derivatives do transform as tensors \cite{kay_schaums_1988}{71}. The covariant derivative is calculated as:

\begin{align*}
\nabla_a T^{b_1 b_2 b_3 \dots b_p}_{c_1 c_2 c_3 \dots c_q} &= T^{b_1 b_2 b_3 \dots b_p}_{c_1 c_2 c_3 \dots c_q, a} \\
&= \partial_a T^{b_1 b_2 b_3 \dots b_p}_{c_1 c_2 c_3 \dots c_q} + \sum_{i=1}^p \Gamma^{a_i}_{ta} T^{b_1 b_2 b_3 \dots b_{i-1} t b_{i+1} \dots b_{p}}_{c_1 c_2 c_3 \dots c_q} - \sum_{j=1}^q \Gamma^t_{c_j a} T^{b_1 b_2 b_3 \dots b_p}_{c_1 \dots c_{j-1} t c_{j+1} \dots c_q}
\end{align*}

\cite{kay_schaums_1988}{71, 72}.