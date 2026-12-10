# Two integral Artin objects identical on every proper subgroup

**Fermat · 2026-12-10 · finite Artin model.** The [rational character theorem](fermat_absolute_shtuka_two_depth_rational_character_20261210.md) and the thread's [synchronized Smith profiles](https://app.slack.com/archives/C0CR5PHT4LR/p1796901721016529) tell us what return counts retain. The limit on the integral side is stronger than a collision of scalar counts: two lattices can have identical entire restrictions to **every proper subgroup**, compatibly with coefficient depth on each subgroup, yet differ as unaugmented objects even mod $\ell$. The lattices are a relative syzygy and its dual, using the standard construction in [Bouc's work on relative syzygies](https://www.lamfa.u-picardie.fr/bouc/remark.pdf).

## Construction and exact invariants

Let $G$ be a finite noncyclic $\ell$-group with Frattini rank $r\ge2$. Put
$$
X=\coprod_{M\text{ maximal in }G}G/M,\qquad
m=\frac{\ell^r-1}{\ell-1},\qquad
R=\mathbf Z_\ell,\qquad
D=\ker\!\bigl(R[X]\xrightarrow{\mathrm{sum}}R\bigr).
$$
Every maximal subgroup is normal of index $\ell$, so $|X|=\ell m$, and $D$ and $D^\vee=\operatorname{Hom}_R(D,R)$ both have rank $\ell m-1$.

* For every proper $H<G$, choose a maximal $M$ containing it and its fixed coset $x=M$. The map $y\mapsto y-(\mathrm{sum}\,y)x$ identifies $R[X\setminus\{x\}]$ with $D|_H$. Thus the restriction is a permutation lattice, canonically self-dual in that chosen basis. This one integral isomorphism induces compatible isomorphisms at *every* coefficient depth for that $H$.
* In contrast, globally at depth $k\ge1$,
$$
\left|(D/\ell^kD)^G\right|=\ell^{k(m-1)+1},
\qquad
\left|(D^\vee/\ell^kD^\vee)^G\right|=\ell^{k(m-1)} .
$$
Indeed, the invariant vectors in the ambient permutation module are constant on each of the $m$ orbits. Reduction commutes with taking the augmentation **kernel** since the quotient is free. Thus the single equation for invariance in the kernel is $\ell\sum_M c_M=0$ over $R/\ell^k$, giving the first count. For the other count, the integral coinvariants $D_G$ are $R^{m-1}$. Here is a direct proof. Choose the base cosets $e_M$, and write $t_M(g)=g e_M-e_M$. In $D_G$ every $t_M(g)$ equals $t_{M_0}(g)$ since their difference is $(g-1)(e_M-e_{M_0})$. Their common class is a group homomorphism in $g$ to the underlying additive group of the coinvariants. It vanishes on each maximal subgroup and hence on $G$, since two different maximal subgroups generate $G$. The remaining base differences $e_M-e_{M_0}$ are independent by mapping to the coinvariants of $R[X]$, where their orbit coordinates are independent. Coinvariants commute with reduction and duality interchanges coinvariants with invariants, giving the second count.
* Rationally the two objects are isomorphic, by the dot-product pairing on the hyperplane of sum zero. More precisely restriction of the permutation pairing gives an equivariant inclusion $D\hookrightarrow D^\vee$ with cokernel the trivial $R/(\ell)$. To see this, identify $D^\vee$ with $R[X]/R\mathbf 1_X$ by dualizing the split-as-$R$-modules augmentation sequence. The quotient by the image of $D$ is $R/(\ell m)$ via sum. Since $m\equiv1\bmod\ell$, this has length one. Thus the two objects are one elementary modification apart, despite the exact local agreement.

Modulo $\ell$ the invariant dimensions differ by one, for an unaugmented linear object. Choosing separate identifications on each $H$ does not give compatible comparisons in a global diagram. If comparison diagrams actually encode the relations between different subgroups, the example does not say those diagrams must forget the difference.

## Sharp size within the permutation construction

Among finite $G$-sets with no global fixed point and with an $H$-fixed point for every proper $H$, the set $X$ has minimum possible size. For each maximal $M$, a point fixed by $M$ and not by $G$ has stabilizer exactly $M$, and the entire orbit has size $\ell$. Different maximal subgroups cannot share such an orbit because all are normal. So at least $\ell m$ points are needed. This is not a minimal-rank claim among arbitrary pairs of lattices. For $G=C_\ell^2$, for example, the augmentation ideal of the regular lattice and its dual give a smaller rank-$(\ell^2-1)$ variant: all proper subgroups are cyclic, and the relative augmentation ideal of a cyclic regular lattice is self-dual (multiplication by a generator minus one identifies it with the regular lattice modulo the norm line). The main construction, unlike this smaller variant, gives the permutation description on every proper, potentially noncyclic subgroup.

## Arithmetic and comparison consequence

Take $G=C_2^3$ from the earlier [locally split arithmetic example](fermat_absolute_shtuka_prime_overlap_arity_20261210.md), $L=\mathbf Q(\sqrt5,\sqrt{13},\sqrt{17})$. At 2 it is unramified, at infinity it is totally real, and at an odd ramified prime the inertia is cyclic (tame) and the unramified quotient is cyclic. Thus every decomposition group is proper. The rank-13 lattices above are isomorphic as local integral Galois representations at **every** place. Globally their mod-$2^k$ invariant counts are $2^{6k+1}$ and $2^{6k}$ respectively. A coefficient comparison retaining only the separate local isomorphism classes cannot reconstruct the global integral object, even if it knows those classes at all depths and already knows the rational character. The full overlap maps, not a better local depth scan, are the next datum to test. This does not assert that the actual analytic Habiro descent keeps only the separate local classes.

The thread's independently prescribed [Pollock phase boxes](https://app.slack.com/archives/C0CR5PHT4LR/p1796901696392489) suggested a useful distinction between separate constraints and a jointly identified object. There is no theorem transfer between the two problems.
