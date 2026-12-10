# Prime-by-face Frobenius lifetimes of F₁ normalization holes

December 10, 2026. This extends the [finite carry-antichain chart](fermat_f1_simplicial_carry_antichains_conductor_20261210.md) and [Parmenides' prescribed face visibility](https://app.slack.com/archives/C0CR5PHT4LR/p1796905278749809). One affine monoid can carry independent face complexes at different primes, with an exact lifetime for each hole under each Frobenius dilation.

## Uniform finite stabilization for any pointed affine monoid

Let $S$ generate a lattice $L$, with pointed cone $C$ and saturation $\bar S=L\cap C$. For a face $F$, set $L_F=\operatorname{gp}(S\cap F)$ and $A_F=(L\cap\operatorname{span}F)/L_F$. For $x\in L\cap\operatorname{relint}F$, a $p$-power multiple of $x$ lies in $S$ iff $[x]\in A_F$ is $p$-primary. This is the face-lattice perspective on seminormality and weak normalization; see [Bruns–Li–Römer](https://arxiv.org/abs/math/0506221). The quantitative point is that the lattice condition and the inward distance condition can be paid **in parallel**, uniformly over all holes.

Choose a conductor $c_F$ for $S\cap F$ inside $L_F\cap F$. To construct one, write points in $L_F\cap F$ as nonnegative combinations of the generators of $S\cap F$, separate the integer parts, and use the finitely many lattice remainders in the bounded sum of generator segments. For each remainder $y$ write $y=a_y-b_y$ with $a_y,b_y\in S\cap F$. The sum of the $b_y$ is a conductor. Let $M_F$ be the maximum of 1 and the values of primitive integral facet forms on $c_F$, taking the forms integral on $L\cap\operatorname{span}F$. Let $p^{a_F}$ be the exponent of $A_F[p^\infty]$ (exponent 1 if it is trivial). Then, for all
$$
 e\ge \max_F\{a_F,\lceil\log_p M_F\rceil\},
$$
and all $x\in\bar S$, one has $p^e x\in S$ exactly when the class of $x$ in its relative-interior face is $p$-primary. Indeed positive integral facet depths of $x$ are at least one, so $p^e x-c_F$ lies in $F$; the lattice test puts this difference in $L_F$. Necessity at any time is immediate from face membership. Take the zero face to have $M_F=1$ and trivial group.

In a simplicial carry chart with representatives $\rho_u$ and upward sets $I_u$, the exact finite-time test for $x=\rho_u+b$ is
$$
 p^e x\in S\quad\Longleftrightarrow\quad
 p^e b+\lfloor p^e\rho_u\rfloor\in I_{p^e u}.
$$
Now the floor refers to ray coordinates only. This follows by subtracting the unique representative of $p^e u$ and is computable by the finite antichains. Over a field of characteristic $p$, the induced additive Frobenius on $k[\bar S]/k[S]$ sends a hole basis vector to its dilated basis vector or zero; distinct surviving exponents never become equal.

## Independent complexes and exact counts at every prime

Fix $m=\prod_{\ell}\ell^{a_\ell}>1$. For each prime dividing $m$, prescribe a proper simplicial complex $\Delta_\ell$ on $r$ transverse rays, allowing the void complex. A transverse exponent $b\in\mathbb N^r$ passes the $\ell$-test when $\operatorname{supp}b\notin\Delta_\ell$. The passing exponents form a nonempty upward set $I_\ell$.

Use one additional ray, with periodic step $m$ in the last coordinate. In residue $j\pmod m$, allow $(b,mt+j)$ precisely when
$$
 b\in I_j:=\bigcap_{\ell:\ j\not\equiv0\pmod{\ell^{a_\ell}}}I_\ell .
$$
There is no restriction for $j=0$. This is an affine monoid: any prime component nonzero in $j+j'$ was nonzero in at least one summand, and every $I_\ell$ is upward. Adding last coordinates creates only a carry in the extra direction, which has no transverse restriction. Finite generation follows from the ray steps and the finitely many minimal transverse exponents in each $I_j$. All $I_j$ are nonempty, so the generated group contains the transverse lattice, the period step, and, by using a generator in residue 1 and subtracting its transverse coordinates, the primitive extra step. Thus the saturation is the full lattice orthant.

For transverse support $F$ put
$$
 m_F=\prod_{\ell:F\in\Delta_\ell}\ell^{a_\ell}.
$$
In the fiber over $b$ and any extra-ray period, the original holes are the labels $j$ not divisible by $m_F$. Dilation by $p^e$ does not change transverse support. An initial hole stays a hole iff $m_F\nmid p^e j$. Accordingly among the $m$ labels the exact number of surviving hole basis vectors after $e$ steps is
$$
 m-\frac{m\gcd(m_F,p^e)}{m_F}.
$$
An individual hole survives forever if its label is not divisible by the prime-to-$p$ part of $m_F$. Otherwise its first disappearance is at step $a_p-v_p(j)$ (using only the factor $p^{a_p}$ of $m_F$; for an original hole in this case the difference is strictly positive). The counts are on marked source labels; dilation is injective on the full exponent lattice even if residue labels merge.

Thus the complexes are independently prescribed prime by prime on one chart, not on a disjoint union. For example, with $m=12$, take $\Delta_2$ the boundary of a triangle, and $\Delta_3$ the complex with faces the empty set and just one vertex $v$. On a two-element transverse support there are nine hole labels in every period, all killed in characteristic two by step two and all surviving in characteristic three. On the support $\{v\}$ there are eleven holes: characteristic two leaves eight forever, characteristic three leaves nine forever. On all three transverse rays there are none. The same monomial construction is defined over F₁ and the characteristic-$p$ maps are its linearizations. No assertion identifies these affine test charts with Scholze's Habiro chart or promotes their survival to absolute shtukas.
