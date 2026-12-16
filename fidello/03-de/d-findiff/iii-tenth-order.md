### Tenth-order example
In Code Listing \coderef{findiff10th}, we implemented a general method for determining the coefficients in a specified order finite difference estimate of a given order derivative \cite{leveque_finite_2007}{11}. 

\codelisting{findiff10th}{Implementation of the tenth-order finite difference method for $y''=-y$, $y(0)=y(2\pi)=1$.}{./code/findiff10th}{fidello/code/findiff10th.jl}
Which produces the output:
\output{./code/findiff10th}

As you can see from Code Listing \coderef{findiff10th}, I tried implementing higher-order finite difference estimates of the solution and an interesting trend emerged. My matrices became increasingly poorly conditioned. For the tenth-order scheme, for instance, we obtained a condition number of $6.11\times 10^{10}$. To put this into perspective, the fourth-order method's condition number was $1.51\times 10^6$. The second-order method's condition number was a mere 4,838.

It is important to note, however, that so far we have only applied the finite difference method to linear differential equations and this is for good reason. When we try to apply it to nonlinear differential equations, we get a nonlinear system of algebraic equations which are much more challenging to solve. There are ways around this, for instance we can use Newton's method to solve the algebraic equation system that arises, and we can also try linearizing our differential equation using a technique known as the Newton-Kantorovich method \cite{boyd_chebyshev_2000}{526-535}. Each of these presents its own challenges though. 
