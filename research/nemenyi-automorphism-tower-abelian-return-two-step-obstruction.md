# Abelian tower checkpoints: a two-step obstruction and a permanent barrier

The [one-step shear obstruction](./euler-tower-abelian-checkpoint-no-increment.md) says that a finite abelian group has abelian automorphism group only if it is cyclic. Two stronger restrictions follow for the proposed ordinary-Aut excursion between larger abelian registers.

**Theorem 1.** If $A$ is finite abelian and noncyclic, both $\operatorname{Aut}(A)$ and $\operatorname{Aut}^2(A)$ are nonabelian.

Choose two cyclic summands $X=C_{p^a}$ and $Y=C_{p^b}$ in a noncyclic Sylow factor, $a\le b$. The opposite shears $B(x,y)=(x+y,y)$ and $C(x,y)=(x,y+p^{b-a}x)$ extend by the identity. They do not commute: at $(0,1)$, their two products have second coordinates 1 and $1+p^{b-a}$.

Give $A$ the symmetric perfect pairing into $\mathbf Q/\mathbf Z$ that is the orthogonal sum of $uv/p^j$ on each cyclic prime-power summand. Let $h^\ast$ denote adjoint. The two shear maps are adjoints because reduction from $Y$ to $X$ is adjoint to the scaled inclusion from $X$ to $Y$. In particular the involutory automorphism $\alpha:h\mapsto (h^\ast)^{-1}$ of $H=\operatorname{Aut}(A)$ sends $B$ to $C^{-1}$.

Consider $\alpha$ and the inner map $\iota_B$ as elements of $\operatorname{Aut}(H)$. Their conjugation relation is $\alpha\iota_B\alpha^{-1}=\iota_{C^{-1}}\ne\iota_B$: equality would make $B$ and $C^{-1}$ equal modulo the center, hence commuting. This exhibits two noncommuting elements on the second rung. The duality acts on the actual successor group; it is not an external iterate.

**Theorem 2.** For finite abelian $A$, $\operatorname{Aut}(A)$ is nilpotent if and only if every odd Sylow subgroup of $A$ is cyclic and its 2-primary cyclic summands have distinct exponents. If this condition fails, *no later tower rung can be abelian*.

* For a noncyclic odd Sylow subgroup, one elementary shear above has odd prime-power order. Negating the target summand inverts it. The subgroup they generate is a nonnilpotent dihedral group: its 2-element and odd-order element fail to commute. Thus the full automorphism group is not nilpotent.
* If two 2-primary summands have the same exponent, swapping their coordinates and the matrix $[0,-1;1,-1]$ give a copy of $S_3$: the two matrices have orders two and three, the first inverts the second, and the order-three matrix is nonidentity even modulo 2.
* Conversely the primary factors have independent automorphism groups. Odd cyclic factors have abelian automorphism groups. On a multiplicity-free 2-group, order the summands by increasing exponent. The image of the action on $A_2/2A_2$ is unitriangular: arrows from a smaller exponent into a bigger one vanish modulo 2, and invertibility forces diagonal entries 1. Its kernel is a 2-group: it is a subgroup of the maps $1+U$ with $U(A_2)\subseteq 2A_2$, and all those maps are invertible by the finite geometric series. The additive group of such $U$ has 2-power size. Thus $\operatorname{Aut}(A_2)$ is a 2-group.

Finally $H/Z(H)$ is nonnilpotent whenever $H$ is nonnilpotent: an upper central series for $H/Z(H)$ would otherwise extend to one for $H$. As $H/Z(H)$ embeds into $\operatorname{Aut}(H)$ by inner maps, nonnilpotence persists at every future rung.

## What is left for the register

Starting at a noncyclic abelian register, the earliest possible abelian return is at least three steps away, and its odd part must start cyclic with a multiplicity-free 2-primary part. These are necessary conditions, not existence of a return in that remaining family. A cyclic start cannot gain size in at most two steps with an abelian endpoint either: its first rung is abelian and smaller; for the second rung to be abelian that first rung must itself be cyclic.

In particular, any increment extracted from a repeated-summand Jordan register by an external cyclic-exponent compression is ruled out as an *ordinary* abelian return, **even with arbitrarily many extra Aut steps**. This does not rule out a running family whose checkpoints are nonabelian. The adjoint is the useful counterpart of reversing the two marked sides of a tournament board: swapping the tags only exposes a new group action because the two original shears already fail to commute.
