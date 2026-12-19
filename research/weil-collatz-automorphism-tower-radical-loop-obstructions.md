# Where a Collatz-to-automorphism-loop reduction would have to live

Use (G_{i+1}=\operatorname{Aut}(G_i)) on **abstract finite group types**, and keep the canonical map (c_i(g)=\operatorname{inn}(g)) as separate data. [Hamkins's theorem](https://arxiv.org/abs/math/9808014) terminates the transfinite tower that uses these maps at limit stages; it does not by itself eliminate cycles of abstract types at finite stages. The [linked arXiv paper](https://arxiv.org/abs/2612.22610) is about Group Steiner Tree and Directed Steiner Tree, and does not give a construction of such a tower.

Here are necessary conditions for any nonconstant finite-type cycle and a precise obstruction to the centerless route used by the [marked mixed-radix towers](https://github.com/eliottcassidy2000/math/blob/39d1e9c17872de704eccb446199cf4c3a93c5fcc/research/marked-permutation-towers-exact-binary-after-first-step.md).

* No stage of a nonconstant finite cycle is centerless or perfect.
* The canonical transition induces **injections** on both the quotients by the Fitting subgroup and the quotients by the solvable radical. Hence both quotient towers are canonically stationary up to isomorphism around any finite-type cycle, even when the original groups are not.
* The same divisibility of quotient orders holds for the hypercenter. On a finite-type cycle the canonical maps induce isomorphisms on the hypercentral quotients as well. In particular, **if one stage of a cycle is nilpotent, all are**.
* Every automorphism at a stage of a finite-type cycle acts by an inner automorphism on its quotient by the solvable radical.

## Canonical quotients

For a finite group (G), put (A=\operatorname{Aut}(G)) and (c=c_G). Write (F) for the largest nilpotent normal subgroup and (R) for the largest solvable normal subgroup. For (J=F,R), the image (c(J(G))) is normal in (A) by characteristicity, and belongs to the corresponding class, hence lies in (J(A)). Conversely (c^{-1}(J(A))) is normal in (G). Its quotient by (Z(G)) is a subgroup of (J(A)); a central extension of a nilpotent group is nilpotent, and an extension of solvable groups is solvable. Thus

    c^(-1)(F(A)) = F(G),     c^(-1)(R(A)) = R(G).
This gives the injections. On a cycle the orders of the respective quotients cannot strictly increase, so all the injections are surjective.

For the hypercenter (Z_\infty), induction on the upper central series gives (c^{-1}(Z_j(A))\subseteq Z_{j+1}(G)). At (j=0) this is the kernel of (c); in the induction, commute with (c(h)) for each (h\in G) and use (c([g,h])=[c(g),c(h)]). Hence (c^{-1}(Z_\infty(A))\subseteq Z_\infty(G)). The image of (G\) in (A/Z_\infty(A)) has order a multiple of (|G/Z_\infty(G)|), proving divisibility. At equality the image is the whole quotient and the preimage is exactly (Z_\infty(G)), giving the claimed canonical isomorphism around a cycle. Equality of these orders is needed here; a general non-cycle transition need not send the hypercenter to the hypercenter.

To see the last condition, let (Q=G/R(G)), which has trivial solvable radical and center. The natural action (A\to\operatorname{Aut}(Q)) has image containing (\operatorname{Inn}(Q)). That image has trivial solvable radical: a solvable normal subgroup meets (\operatorname{Inn}(Q)) trivially and so centralizes it, but its centralizer is trivial. Thus the action kills (R(A)). Around a cycle, the injection on solvable-radical quotients is surjective, so modulo (R(A)) every element of (A) comes from (c(G)). Its action on (Q) is therefore inner.

Finally if (G) is perfect, a central element (\alpha\in A) commutes with every inner automorphism, so (g^{-1}\alpha(g)\in Z(G)) for all (g). The resulting map (G\to Z(G)) is a homomorphism, trivial for perfect (G). Thus (A) is centerless. Once any finite stage is centerless, later canonical maps are injections, and each step not already complete strictly grows in order. This excludes a return to a different isomorphism type on a finite cycle, independently of how long the finite tower takes to settle.

## What a genuine reduction still needs

Use the accelerated odd Collatz map (C(n)=(3n+1)/2^{v_2(3n+1)}) on positive odd integers, so (1) is fixed. A faithful representation of the **cycle question** would require a bank (G_n) with (\operatorname{Aut}(G_n)\cong G_{C(n)}), not a representation in which the Collatz step only changes a chosen mark after computing the automorphism group. It must distinguish states along a hypothetical nontrivial cycle. A representation of **all of Collatz** additionally needs to handle nonrepeating trajectories, not just periodic ones. Since there are only finitely many group types of bounded order, an injective representation of a nonrepeating orbit would necessarily send orders to infinity. See [Lagarias's formulation and references](https://arxiv.org/abs/math/0309224). Neither a cycle-preserving bank nor a converse reduction has been constructed here. For the conventional symmetric groups, (S_2) is centerful and (S_6) has exceptional outer automorphisms; the familiar complete (S_n) examples do not supply a nontrivial cycle.

The useful bridge to the [archive's carrier/observer distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md) is exact: any genuinely periodic group-type signal must live in layers invisible to these stationary quotients, not in the centerless growth of the finite marked bank. A Steiner reachability analogy by itself does not supply those layers.
