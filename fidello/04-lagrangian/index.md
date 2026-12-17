@def hassim=false;
@def title="Lagrangian mechanics — Fidello"
@def mintoclevel=1

Lagrangian mechanics is one of four major formulations of classical mechanics with the others being Newtonian mechanics, Hamiltonian mechanics and the Hamilton-Jacobi equation. In Lagrangian mechanics, we define a quantity known as the Lagrangian of our physical system:
\begin{align}
    L &\def T - V. \label{L}
\end{align}
Where $T$ is kinetic energy and $V$ is potential energy of our entire physical system. It is important to note that only conservative forces contribute to $V$. Lagrangian mechanics **can** account for non-conservative (i.e. dissipative) forces, too, but we will get to how one handles them later. 

The distinction between conservative and non-conservative forces is whether they change the net energy of your system. For instance, gravity does not because any increase in kinetic energy it causes is balanced by a corresponding reduction in potential energy. Likewise, any loss of kinetic energy caused by gravity is balanced by an increase in potential energy. Consequently, it is a conservative force. Air resistance, however, is a non-conservative force because the losses it causes in kinetic energy are not balanced by increases in potential energy. 

\toc
\includemd{fidello/04-lagrangian/a-euler-lagrange-equations.md}
\includemd{fidello/04-lagrangian/b-stationary-action-principle.md}
\includemd{fidello/04-lagrangian/c-terminology.md}
\includemd{fidello/04-lagrangian/d-non-conservative-forces.md}
\includemd{fidello/04-lagrangian/e-examples.md}
\includemd{fidello/04-lagrangian/ei-single-pendulum.md}
\includemd{fidello/04-lagrangian/eii-wo-air-resistance.md}
\includemd{fidello/04-lagrangian/eiii-w-air-resistance.md}
\includemd{fidello/04-lagrangian/f-two-body-problem.md}
\includemd{fidello/04-lagrangian/g-three-body-problem.md}
\includemd{fidello/04-lagrangian/h-n-body-problem.md}
\includemd{fidello/04-lagrangian/i-double-pendulum.md}

---

← [Differential equations](/fidello/03-de/) | [Table of contents](/fidello/) | [Hamiltonian mechanics](/fidello/05-hamiltonian/) →
