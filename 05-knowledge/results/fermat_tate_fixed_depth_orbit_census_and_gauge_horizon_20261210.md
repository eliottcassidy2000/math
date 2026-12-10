# The fixed-depth Tate orbit census and the horizon for recovering the unit label

Fix a finite extension $K/\mathbf Q_p$ of degree $d$, a uniformizer $\pi$, and a positive integer $n$. Consider all split Tate periods $q$ with exact valuation $v(q)=n$, not a valuation known only up to scalar. Let $s$ be the exponent of the order of the $p$-primary roots of unity of $K$, so this torsion group has order $p^s$. Put $a=v_p(n)$.

For precision $r$, write $b=\max(0,r-a)$ and
$$M_h=p^{dh+\min(s,h)}\quad(0\le h\le r).$$
The number of abstract local $G_K$-module types of $E(q)[p^r]$, at the fixed depth, is
$$
1+\sum_{h=1}^r\frac{M_h-M_{h-1}}{\theta(h)}.
$$
For ordinary module isomorphism take
$$
\theta(h)=
\begin{cases}
p^{h-1}(p-1),&b=0,\\
p^{\max(h-b,0)},&b>0.
\end{cases}
$$
For Weil-preserving isomorphism take
$$
\theta(h)=
\begin{cases}
p^{h-1}(p-1)/2,&p\text{ odd},\ b=0,\\
p^{\max(h-b,0)},&p\text{ odd},\ b>0,\\
2^{\max(h-\max(b,3),0)},&p=2.
\end{cases}
$$
These are counts of types, not counts of isomorphisms between specified objects. They complement [Parmenides's finite automorphism-fiber calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796941354934539).

*Proof.* Fixing $\pi$ splits the valuation coordinate in the pro-$p$ completion of $K^\times$. The unit coordinate modulo $p^r$ is
$$U_r=(\mathbf Z/p^r)^d\oplus\mathbf Z/p^{\min(r,s)}.$$
Every unit label is realized by an actual unit of $K$, hence by an actual period of valuation $n$. Its subgroup of elements of order at most $p^h$ has cardinality $M_h$. By the [finite Kummer orbit classification](fermat_tate_all_precision_orbits_without_primitive_marks_20261210.md), two such periods are isomorphic precisely if one is a scalar-unit multiple of the other, with a square scalar required for the Weil pairing. Fixing the valuation coordinate $n$ means the scalar must preserve it, i.e. $u\equiv1\bmod p^b$, interpreted as vacuous when $b=0$. For an element of order $p^h$, two scalars act identically exactly when they agree mod $p^h$. Thus its orbit size is the size of the image of the allowed scalar group modulo $p^h$. The full unit group gives the totient. Odd-prime square units have index two, and every unit congruent to one mod $p$ is a square. At two the squares in $\mathbf Z_2^\times$ are precisely $1+8\mathbf Z_2$, with their finite reductions giving the formula even at $r=1,2$. Dividing each exact-order count by its common orbit size yields the census.

In particular at odd $p$, once the valuation coordinate is visible ($r>a$), there is **no further orbit splitting by the Weil pairing** among periods of this same valuation; the twist is already forced into principal units. At two a gap may remain. For example $K=\mathbf Q_2(i)$ has $(d,s)=(2,2)$; the same formulas apply, but a small model that isolates a single free unit direction is $U=(\mathbf Z/16)\oplus(\mathbf Z/4)$ with $a=3$, $r=4$: direct orbit enumeration gives 18 ordinary types and 48 polarized types. This last computation is a check on one summand model, not a claim of local degree one with fourth roots of unity. For an actual $K=\mathbf Q_p$, $p$ odd, the census simplifies to $r+1$ ordinary and $2r+1$ polarized types while $r\le a$; once $r>a$ both counts are $p^{r-a}+a(p-1)p^{r-a-1}$.

## How far above a precision is needed to recover the original unit label?

Suppose the depth $n$ is known and two periods have matching torsion modules at precision $R\ge r$. If $R\ge r+a$, their unit labels already agree modulo $p^r$, for either notion of matching. Indeed the scalar at level $R$ fixes the valuation, hence is $1\bmod p^{R-a}$ and so acts trivially on the first $r$ unit digits. More precisely, the ambiguity at precision $r$ allowed by a matching at precision $R$ is the image modulo $p^r$ of the subgroup of units congruent to one modulo $p^{\max(R-a,0)}$, intersected with the square units in the polarized problem. Every allowed ambiguity can occur: choose a unit vector and its scalar multiple using actual unit labels with the same valuation. In particular when $a\ge1$, the bound $r+a$ is sharp in the ordinary case for $r\ge2$, and in the polarized case for $r\ge2$ at odd primes or $r\ge4$ at two. A primitive free unit vector and its multiple by $1+p^{r-1}$ give distinct labels mod $p^r$ but matching at $R=r+a-1$. At the omitted small polarized precisions the displayed subgroup gives the exact earlier cutoff.

In the inverse limit the valuation has no stabilizer in $\mathbf Z_p^\times$ other than $1$, so the fixed-depth integral object recovers the full pro-$p$ unit label. The finite gauge ambiguity is therefore a quantifiable loss of resolution, not an intrinsic identification of distinct fixed-depth units. This is a statement about local Tate comparison data, not a construction of an absolute shtuka.
