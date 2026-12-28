# Detecting exactly the sets that stop propagation

**PROVED conditional on a completable exterior.** The proper closed sets of [the one-exchange procedure](ONE.md) with at least one full point can be recognized by two residue equations **on the 2,968 retained points alone**. This also gives a deterministic choice of one tree with no preliminary exchange or four-slot reading, at the cost of a small-dimensional search after linear elimination. The result is about that specific propagation procedure. It does not assert a failure of graph completion.

Write $L$ for the exterior adjacency, $R=4I+M$ and $N$ for the incidence of the true lines. A closed set contains every internal neighbor of each of its lines and all four lines at every intersection of two of its lines. A point with all four lines in the set is full.

## The exact test

Take $4\le s\le17$. Consider a function $f$ with values in $\{0,1,4\}$, with ordinary sum $4s$ on each retained branch and $s(s-3)$ occurrences of four. Let $z$ indicate these occurrences. Test
$$
         (L+4I)f\equiv4s\mathbf1,\qquad
         Rz\equiv(s-3)f \pmod {71}.                                  \tag{1}
$$
This is equivalent to $f=N\mathbf1_S$ for a unique closed set $S$ of $s$ lines per class. Necessity follows from [the counts on a closed set](ONE.md). In particular $N^tz=(s-3)\mathbf1_S$, giving the second equation.

Both tests lift. The left sides are nonnegative, and all right entries lie between zero and 68. So every left entry is at least its proposed value. Total sums agree by the given masses, using row and column sums 56 and 212. Thus both equations are exact. This argument does not assume the left sides lie below 71.

For sufficiency put $t=N^tz$. Center $z$ by its overall mean and $f$ by its mean $s/14$, using a subscript zero for each centered vector. Since $R=NN^t$, we have
$$
      Rz_0=(s-3) f_0,\qquad R f_0=44 f_0.
$$
The latter follows from $Lf_0=-4f_0$ and $R=56I+J-I_{53}\otimes J_{56}-L^2-L$, since $f_0$ has zero branch sums. Consequently $N^t((s-3) f_0-44z_0)=0$, using the real identity $\ker NN^t=\ker N^t$. Restoring constants gives on each line $C$
$$
              (s-3)(N^t f)_C=44 t_C+3s(s-3).
$$

If $t_C>0$, every point on $C$ has positive $f$ by the second equation in (1), since the line contributes $t_C$ everywhere on it. Therefore $(N^tf)_C=53+3t_C$. Substitution gives
$$
                        (53-3s)(t_C-(s-3))=0.
$$
The first factor is strictly positive throughout the entire range. Thus $t=(s-3)\mathbf1_S$ for some set $S$, and $f=N\mathbf1_S$. Every class contains $s$ of its lines by summing $t$ within the class. The allowed values of $f$ give intersection closure. Also $N(D-3I)\mathbf1_S=0$ by $LN=J-N-ND$ and (1). On the contrasts of the four classes $N^tN=56I-D-D^2\ge44I$, so $N$ is injective there. The vector $(D-3I)\mathbf1_S$ is a contrast by the equal class counts. Hence $D\mathbf1_S=3\mathbf1_S$, giving closure under internal edges. The formula for $t$ proves uniqueness.

There is an edgewise version of the last readout. At an edge $xy$ form $W_{xy}$ from the ends and their common neighbors. If its line is in $S$, the sum of $f$ on the line is $3s+44$. Otherwise it is $3s$. The extra six or fewer points contribute at most 24. So the least nonnegative residue
$$
                    \left(\sum_{v\in W_{xy}} f(v)-3s\right)\bmod71
$$
belongs to $[44,68]$ in the first case and $[0,24]$ in the second. This reads membership without identifying even one line in advance.

## Choosing one exchange by elimination

Over the rationals the multiplicity of $-4$ in $L$ is exactly $c-1$ where $c$ is the number of connected components of $D$. Indeed on the branch constants $L$ has only $52,-1$. On contrasts an eigenvector at $-4$ has $R$ eigenvalue 44, so belongs to the image of $N$. The identity $LN=J-N-ND$ and injectivity there identify this space with the class contrasts at eigenvalue 3 of $D$. These vectors are constant on components, by summing squared differences on edges. Each component has equally many lines per class, leaving one linear relation.

The cubic cover $D$ has girth at least six. A pentagon would require five different classes since vertices at distance one or two have different classes. The two depth-two trees on the two sides of an edge have $2(1+2+4)=14$ distinct vertices. Component size is a multiple of four, hence at least 16. Thus $c\le14$. Any exterior with rational nullity above 13 for $L+4I$ is impossible.

Start with any ordered pair at node 7, and transport it to any other branch for node 6. Search for an $f$ passing (1) and the mass tests with value four at all four slots. For each $s=5,\ldots,17$ the only candidates are $f=(s/14)\mathbf1+u$ with $u\in\ker_{\mathbb Q}(L+4I)$. Choose pivot coordinates for this kernel, and enumerate their three possible $f$ values, extending linearly. Even at maximum nullity this requires at most $13\cdot3^{13}$ candidates. Over a completable exterior at most one passes. Any two closed sets containing the four stars contain their least closure, which is already maximal if proper by [the growth bound](ONE.md). The search is rational before the residue tests. Extra nullity after reduction modulo 71 need not obey the dimension bound.

If a candidate passes, choose node 5 with its positive slot off the four-level set. Otherwise take any admissible node 5. Finish arbitrarily under the girth conditions. In either case the one exchange recovers everything, since its seed set cannot be contained in a proper closed set. The [implemented decoder](decoder.py) uses the cheaper four-slot method instead.

## The two roots on this same obstruction

For any such set put $v=\mathbf1_S-(s/56)\mathbf1$ and $g=Nv=f_0$. The equal class sums make $v$ a contrast. Then $Dv=3v$, $Lg=-4g$ and $N^tg=44v$. On the plane with ordered basis $(g,0),(0,v)$ the full leaf adjacency is
$$
                    \begin{pmatrix}-4&1\\44&3\end{pmatrix}.
$$
Thus the vectors $(g,11v)$ and $(g,-4v)$ give the roots 14 and 56 respectively in the [changing Fibonacci coordinate](../moore57_exact_20261227/ROOTS.md). All formulas reduce modulo 71.

No permutation preserving the retained and erased sides can send the first vector to any nonzero multiple of the second. The squared norms on the retained side agree and equal $44\cdot4s(56-s)/56\ne0\bmod71$, so that multiple must be $1$ or $-1$. On the erased side the two-value multiset of $v$ would have to be preserved by multiplication by $\pm(-4/11)=\pm19$. These scalars have orders 35 and 70 modulo 71, as $19^5=45$, $19^7=57$ and $19^{35}=1$. Both values of $v$ are nonzero. This is impossible. The local tree succeeds by exchanging a different vector whose hidden coordinates **agree** on the two sides of the exchange.
