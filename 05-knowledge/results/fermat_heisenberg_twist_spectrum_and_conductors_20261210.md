# The central-twist spectrum and the Swan cost of monomial Heisenberg lifts

Let $k=\mathbf F_q$, $q=p^f$, and $K=k((t))$. Fix marked Artin–Schreier characters $a=t^{-m}$, $b=t^{-n}$ for $0<m<n$, $p\nmid mn$. Let $U=U_3(\mathbf F_p)$ and choose the minimizing lift from the [monomial break calculation](fermat_monomial_heisenberg_minimal_wild_break_20261210.md). Denote its highest upper break by $B_*$, equal to $m+n$ when $p\mid m+n$ and $n+m/p$ otherwise.

## 1. All twists, not just the optimizer

The set of actual marked lifts is a torsor for $H^1(K,\mathbf F_p)$ under central twisting. For an additional twist $\chi$ about the optimizer, write $\ell(\chi)$ for its highest break, using zero for unramified classes. Its resulting highest upper break is
$$B(\chi)=\max(B_*,\ell(\chi)).$$
In fact, with $E=K(x)$, $x^p-x=t^{-m}$, the optimizing central equation has $E$-break $\psi_{E/K}(B_*)$, strictly above the other $E$-mark. If $\ell(\chi)\le m$, its restriction is below that break. Otherwise restriction gives exact break $\psi_{E/K}(\ell(\chi))$ by the subgroup theorem for upper ramification. Equality with $\psi_{E/K}(B_*)$ is impossible: $B_*$ is either fractional or a positive integer divisible by $p$, whereas $\ell(\chi)>0$ is prime to $p$. Thus the maximum rule is exact with no exceptional cancellation after recentering. This account includes unramified twists, which do not affect the break.

Put $N_p(D)=\lfloor D\rfloor-\lfloor D/p\rfloor$. A break bound $D$ permits no lifts if $D<B_*$. If $D\ge B_*$, the number of actual marked lifts with highest break at most $D$ is $p\,q^{N_p(D)}$: each allowed prime-to-$p$ positive pole contributes one free coefficient in $k$, and the constant Artin–Schreier group has size $p$. Under conjugation by $U$, lifts with fixed abelian mark are instead counted by $q^{N_p(D)}/p$. Indeed conjugation changes the central character by the span of $a,b$ (up to choice of signs). This is a two-dimensional $\mathbf F_p$-space, entirely below $B_*$, so every orbit has $p^2$ elements and the cutoff is stable. The multiplicity of the minimal break is obtained by putting $D=B_*$; after that, jumps occur precisely at the positive integers prime to $p$.

For odd $p$ and odd $m,n$, fix the full marked quotient over $K_0=k((s))$, $s=t^2$, coming from the sign action. Central twists downstairs have trivial action on the coefficient and restrict bijectively to invariant upstairs characters by the degree-two inflation–restriction sequence. Thus the only allowed positive poles upstairs are even. A highest-break cutoff $D_0\ge B_*/2$ downstairs admits exactly
$$
p\,q^{\lfloor D_0\rfloor-\lfloor D_0/p\rfloor}
$$
actual marked mixed lifts, and none at lower cutoff. This count is also unchanged by conjugation preserving the fixed full quotient map: its image in the finite quotient is all of $V\rtimes C_2$, $V=U/Z(U)$. The center of $V\rtimes C_2$ is trivial for the sign action in odd characteristic; only central conjugations upstairs preserve that full map, and they act trivially. This is a labeled count for a fixed tame-and-abelian mark, not an unmarked extension count.

## 2. The whole group filtration is determined by three numbers

All lifts over $K$ are totally ramified. Otherwise the unramified quotient of the $p$-group $U$ would supply a nonzero unramified $\mathbf F_p$-character, contradicting the independence and positive breaks of all nonzero combinations of $a,b$. For a lift of highest break $B$, the positive upper breaks are $m,n,B$ and the orders across them are $p^3,p^2,p,1$. Before the first jump the image on $V$ is full, hence the group is all of $U$. Between $m$ and $n$ its image on $V$ is one-dimensional; a normal subgroup containing a noncentral element contains the full center, by the nondegenerate commutator pairing. Between $n$ and $B$ it is nontrivial but contained in the center, hence equals the center. The corresponding lower breaks are
$$m,\quad m+p(n-m),\quad m+p(n-m)+p^2(B-n).$$
The different exponent over $K$ is therefore
$$
(m+1)(p^3-1)+p(n-m)(p^2-1)+p^2(B-n)(p-1).
$$
In the quadratic tame case the different exponent of the full extension over $K_0$ adds $p^3$ by transitivity of the different. These calculations use the standard filtration and different formulas in [Serre, *Local Fields*, Chapter IV](https://link.springer.com/book/10.1007/978-1-4757-5673-9).

A nonlinear irreducible representation of $U$ has degree $p$ and nontrivial central character. For example induce a character of a maximal abelian subgroup extending a given nontrivial central character: its conjugate orbit has size $p$, giving an irreducible representation of degree $p$. The $p-1$ representations so obtained, together with the linear characters of $V$, exhaust the degree sum of $U$. The center lies in every nontrivial wild group, so a nonlinear representation has no invariants at any positive level through $B$ and has all invariants thereafter. Its Swan conductor is $pB$. It extends in two ways across the quadratic action, since the central character is unchanged and an intertwiner can be normalized to square to one; the two extended Swan conductors downstairs both equal $pB/2$. The shallowest nonresonant lifts give $pB_*=pn+m$, and odd $m,n$ make this even in the quadratic case. Integral Swan conductors coexist with the fractional group break.

Everything here is on the auxiliary formal field at length one. The spectral count uses fixed monomial marks, and does not infer nonabelian ramification formulas on a genuine analytic chart.
