@def hassim=false;
@def hasmath=true
@def title="Delta functions — Prerequisite mathematics — Fidello"
@def mintoclevel=1

The Kronecker delta function is a function that takes two indices and returns zero if the two indices do not equal and one otherwise. That is:
\begin{align*}
\delta_{ij} &= \begin{cases}
0,\quad i\neq j \\
1,\quad i = j
\end{cases}
\end{align*}
\cite{kay_schaums_1988}{3}. The indices for the Kronecker delta can also be written as superscripts, or as a mixture of one subscript and one superscript \cite{kay_schaums_1988}{3}.

The Dirac delta function is often seen as the continuous counterpart to the Kronecker delta function. It is defined as:
\begin{align*}
\delta(x) &= \lim_{\epsilon \rightarrow 0} \begin{cases}
0,\hspace{1cm} &|x| \geq \dfrac{\epsilon}{2} \\
\dfrac{1}{\epsilon}, &-\dfrac{\epsilon}{2} < x < \dfrac{\epsilon}{2}
\end{cases}
\end{align*}
\cite{mcmahon_demystified_2005}{108}. An interesting quality of the Dirac delta function is called its sampling property, which is illustrated in the following integral:
\begin{align*}
\int_{-\infty}^{\infty} f(x) \delta(x-a)dx = f(a)
\end{align*}
\cite{mcmahon_demystified_2005}{109}.