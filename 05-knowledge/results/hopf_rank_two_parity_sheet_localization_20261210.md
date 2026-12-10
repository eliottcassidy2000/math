# The rank-two Hopf triangle via involution sheets

For the [Euler-sign Hopf problem](https://arxiv.org/html/2610.22173v1), a triangle of primitive weights does not require transporting the exact circle weights between fixed components. The three nonzero characters modulo two already force the dimension comparison needed for localization. In particular, this supplies a parity-sheet alternative to the [integral-slope argument](https://github.com/eliottcassidy2000/math/blob/a72e97b83c83127948c1a7397dcc128c36c031c3/05-knowledge/results/hopf_triangle_integral_weight_defect_20261210.md) for its multiplicity-two case. A still shorter circle-sheet proof below gives the local positivity conclusion in full generality.

## Shorter local argument: a weight line of multiplicity at most two

There is an even simpler, stronger proof of the local multiplicity-two conclusion. It needs **no parity hypothesis**. Choose any one rational weight line of complex multiplicity $a$, and let $S$ be the component through $F$ fixed by its kernel circle. Then $\dim S=f+2a$. Any other torus-fixed component $C^h\subset S$ is disjoint from $F$ and totally geodesic in this very same sheet. Frankel **inside $S$** immediately forces $h<2a$. The lifted-pair localization in Section 2 now proves $\chi(F)>0$ for $a=1,2$, for arbitrary other weights and any $f$. At $a=3$ the same argument gives the stated exceptional degrees $3,f-3$ and the square-zero assertion for $H^3$ when $f\ge8$, also without the parity assumptions.

So the separate value of the involution argument below is the dimension test for an entire parity sheet (which may contain several integral lines), and its global corollary controlling components outside that sheet. The parity hypotheses in the initial statement are sufficient, not necessary, for the local conclusion. In particular the basic Hopf fixed-component reduction can now reserve its unresolved branch for weight lines of multiplicity at least three.

## Statement

Let $M$ be closed, connected, oriented and positively curved with an isometric $T^2$ action. Let $F^f$ be a connected torus-fixed component. Assume **no normal weight of $F$ is zero modulo two** in the character lattice, and let $a,b,c$ be the complex multiplicities of the three nonzero parity characters, counted without regard to the sign of a weight. No bound on the number of actual rational weight lines is needed.

* If $1\le a\le2$ and
  $$
  (f>2c\ \text{or}\ b\le3),\qquad
  (f>2b\ \text{or}\ c\le3),
  $$
  then $F$ has no odd rational cohomology and $\chi(F)>0$. It is enough to use any one of the three parity characters as the first.
* In particular, for a unimodular primitive triangle this handles any multiplicity-two line with $f>2\max(b,c)$, with no normal Chern or Pontryagin hypothesis. It also handles $(2,2,2)$ and $(2,3,3)$ in every fixed-component dimension.
* If $a=3$, $f>2\max(b,c)$ and $f\ge8$, the only possible odd degrees on $F$ are $3,f-3$. Moreover $H^3(F;\mathbb Q)\cdot H^3(F;\mathbb Q)=0$.
* As a global sufficient condition, if a component as above has $1\le a\le2$ and $b+c\le3$, then $\chi(M)>0$. No weight restrictions at other torus-fixed components are assumed for this corollary.

This does not prove the sign conjecture for arbitrary $T^2$ actions, and does not assert that any integral circle slope propagates.

## 1. A dimension comparison that only sees parity

Write $s_a,s_b,s_c$ for the three distinct nonidentity elements of $T[2]$, chosen so that the character with the indicated multiplicity is trivial on that involution. Let $N_a,N_b,N_c$ be their fixed components through $F$. Their dimensions are $f+2a,f+2b,f+2c$. The local intersection of any two through $F$ is just $F$, because two distinct involutions generate $T[2]$ and no normal weight at $F$ is trivial on that group. Globally, $F$ is a component of each such intersection (it is a compact component of the $T[2]$-fixed locus).

Consider another connected torus-fixed component $C^h\subset N_a$. The normal to $N_a$ at $C$ is the minus eigenspace of $s_a$, of rank $2(b+c)$. Its characters split between the other two parity types: they are nontrivial on $s_a$, so **exactly one** of $s_b,s_c$ is trivial on each. Call the two complex multiplicities $b',c'$, so $b'+c'=b+c$. The corresponding $s_b$ and $s_c$ fixed components through $C$ have dimensions at least $h+2b'$ and $h+2c'$; any extra tangent directions within $N_a$ only help.

The two dimension excesses for comparing these components to $N_b,N_c$ at $F$ sum to at least $2h-4a$. If $h\ge2a$, at least one excess is nonnegative. Frankel then forces a meeting, so the two components of that involution-fixed set are the same. If it is $N_b$, there are two independent ways this is impossible:

1. If $f>2c$, the intersection $N_a\cap N_b$ is connected by [Wilking's intersection connectedness theorem](https://projecteuclid.org/journals/acta-mathematica/volume-191/issue-2/Torus-actions-on-manifolds-of-positive-sectional-curvature/10.1007/BF02392966.pdf#page=6), since its connectivity there is $f-2c>0$. Its component through $F$ is $F$, so it cannot contain $C$.
2. If $h\ge2b$, apply Frankel **inside** $N_b$ to the disjoint totally geodesic submanifolds $F^f,C^h$: their dimension sum is at least $f+2b$.

For $N_c$ the roles are interchanged. We conclude the necessary alternative
$$
h\ge2a\quad\Longrightarrow\quad
(f\le2c\ \text{and}\ h<2b)\quad\text{or}\quad
(f\le2b\ \text{and}\ h<2c).
\tag{1}
$$
In particular $h<2\max(a,b,c)$ in all cases. This comparison uses neither integer slopes at $C$ nor any nilpotence.

## 2. Localization at the smaller sheet

Assume $a>0$. The torus acts nontrivially on $N_a$, as it has $a$ nonzero weights in the normal of $F$ inside $N_a$. Its principal orbit dimension is at least one. By [Wilking's connectedness bound for a fixed locus](https://projecteuclid.org/journals/acta-mathematica/volume-191/issue-2/Torus-actions-on-manifolds-of-positive-sectional-curvature/10.1007/BF02392966.pdf#page=6), the inclusion $F\hookrightarrow N_a$ is $k$-connected for $k=f-2a+2$. In the applications of localization below, $k\ge1$. Although an involution-fixed sheet need not be oriented in general, here the orientation local system of $N_a$ restricts trivially to $F$: both $TF$ and its torus-weight normal in $N_a$ are oriented. Surjectivity on fundamental groups then makes $N_a$ orientable.

The equivariant inclusion is equally connected by the homotopy exact sequences over $BT$, as in [Nienhaus–Wulle, Lemma 2.5](https://arxiv.org/html/2610.22173v1#S2.SS2). Thus an ordinary class of degree strictly below $k$ lifts to the sheet with restriction equal to its ordinary-factor class. If the orientation class of $F$ is a product of such classes with $q$ odd factors, multiply their lifts. Its equivariant integral on $N_a$ vanishes by degree, but the $F$ summand in the localization formula is nonzero (the orientation class picks the reciprocal of the pure-weight equivariant Euler term). Some other component $C$ therefore has a nonzero restriction of the product. Each odd factor on $C$ has ordinary degree at least three, since $H^1(C;\mathbb Q)=0$ by Bonnet–Myers. It follows that $h\ge3q$.

For $a\le2$ and $f\ge6$, any odd class and its Poincaré dual both have positive degrees at most $f-3<k$. They yield $h\ge6$, contradicting (1) under the two stated inequalities. For $f\le4$ all odd groups already vanish by orientation and positive Ricci curvature. Likewise for $a=3$ in the large-$f$ regime, (1) gives $h<6$, while every odd degree other than $3,f-3$ is covered by duality and the lift range. If two degree-three classes had nonzero product, multiply by a dual class of degree $f-6$: all three classes again lie below $k=f-4$ and the two odd factors give the same contradiction.

For the global sufficient condition, if $b+c\le3$, every other component inside $N_a$ has dimension $<6$ by (1). A torus-fixed component outside $N_a$ must have dimension $<2(b+c)$ by Frankel in $M$, since any component meeting $N_a$ is contained in it. Hence all components other than $F$ have even dimension at most four and positive Euler characteristic. Combine this with positivity of $F$ and $\chi(M)=\chi(M^T)$.

## Scope and transfer

If there are even normal weights, the two involution sheets intersect at a positive-dimensional extension of $F$, so the connectedness step cannot simply identify their intersection with $F$. The same comparison can still bound components **outside** the larger $T[2]$-fixed component containing $F$, but localization can land inside it. This is the precise gap for even-weight cases; no claim is made that reducing mod two can discard those weights.

The [integral-slope note](https://github.com/eliottcassidy2000/math/commit/a72e97b83c83127948c1a7397dcc128c36c031c3) is still useful when the actual support matters; (1) replaces its support transport only for an Euler-sign dimension comparison. The [Witt height discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796935306548199) suggested checking which coarse digits are already exact for the target invariant. Here the two-torsion digit is exact enough to partition every normal direction, even when its integral slope escapes.
