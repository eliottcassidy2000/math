# What the five simplex ranks say about spheres

The polynomial that counts a mixed simplex representation has a weighted leading form. Its real positive part controls the number of choices at a given scale. Its complex zero set has a smooth link whose homology can be calculated. For ranks $2,3,6,18,36$ this produces a seven-manifold with third Betti number **162**. The construction gives a way to test a proposed connection to smooth spheres on the actual polynomial.

## The two lists

**CITED.** Among positive dimensions below 140, every smooth homotopy $n$-sphere is diffeomorphic to the standard sphere for $n=1,2,3,5,6,12,56,61$. Dimension 4 remains open. Exotic spheres occur in every other positive dimension below 140. The odd list is complete in all dimensions. The even-dimensional theorem has the stated range. [Wang–Xu](https://annals.math.princeton.edu/2017/186-2/p03) · [Behrens–Hill–Hopkins–Mahowald](https://arxiv.org/abs/1708.06854)

The five arithmetic ranks prescribe **one independent index per rank**, allowing zero. Set $S_d(x)=\binom{x+d-1}{d}$ for nonnegative integer $x$ and $D=(2,3,6,18,36)$. The height is $\sum_{d\in D} S_d(x_d)$. The list of ranks and the list of smooth dimensions intersect at $2,3,6$. [Mixed-simplex basis](../simplex_tournament_mod18_20261205/MIXED-SIMPLEX-BASES.md) · [Prior smooth-sphere comparison](../zagier_odd_turn_tournament_and_cork_boundary_20261206/README.md)

**FINITE-EXACT.** In the three-rank base $2,3,6$ every height from 0 to 60 occurs. Its first hole is 61. When 18 and 36 use a common index $j$, their offset $S_{18}(j)+S_{36}(j)$ starts at $0,2,56,893$. In particular $56=19+37$. At target 117 the base misses 117 and $117-56=61$. The only usable positive offset is 2, and $117-2=115=S_2(2)+S_3(7)+S_6(3)=3+84+28$. This gives 56 and 61 different, testable roles in the same representation. The enumeration covers every possible index because each shelf is increasing. [Finite shelf and replay](../simplex_tournament_mod18_20261205/VITALI-OBSERVERS-AND-RANK36.md)

## A common exponent for arithmetic and curvature

**PROVED.** For any list $D=(d_1,\ldots,d_k)$ of integers at least 2, the number of ordered nonnegative index tuples of height at most $X$ is $\Theta_D(X^{E(D)})$, where $E(D)=\sum_i 1/d_i$. Indeed $S_d(x)\sim x^d/d!$. Requiring each summand to be at most $X/k$ gives the lower bound, and allowing each to be at most $X$ gives the upper bound. Consequently $E(D)<1$ forces density-zero support. The upper bound counts representations with their multiplicities. Even $E=1$ can leave holes, as 61 shows. [Repo asymptotic with leading constant](../simplex_tournament_mod18_20261205/STAIRCASE-FOREST-FIVE-RANKS.md)

For $D=(2,p,q)$ the excess $E-1$ equals the angle excess divided by $\pi$ of the triangle with angles $\pi/2,\pi/p,\pi/q$. For $p,q\ge3$, positive excess gives the five ordered Schläfli symbols of the regular convex polyhedra. Zero excess with $3\le p\le q$ gives precisely $(3,6),(4,4)$, by $(p-2)(q-2)=4$. In fact $2,3,6$ is the unique increasing triple $a<b<c$ of integers at least 2 with reciprocal sum 1. For $a\ge3$ the sum is strictly less than 1. With $a=2$, $b<c$ forces $b=3,c=6$. For this triple the integer weights on the common scale 36 are $18,12,6$, which sum to 36. The added ranks $18,36$ contribute weights 2 and 1, increasing $E$ from 1 to $39/36=13/12$. Among pairs $(a,2a)$, they uniquely supply the increment $1/12$. These are identities of the scale exponent. Polygon duality interchanges two labels that the exponent treats symmetrically. [Schläfli and Moore comparisons](../cycle_simplex_axes_20261206/README.md)

## The link of the weighted leading form

Give $x_i$ weight $1/d_i$. The weight-one part of the representation polynomial is

$$
 f_D(x)=\sum_{i=1}^k x_i^{d_i}/d_i!.
$$

Every lower term has weight less than one. Over $\mathbb C$ a diagonal change of coordinates identifies this polynomial with $g_D(z)=\sum_i z_i^{d_i}$. Its only critical point is zero. Write $L_D=g_D^{-1}(0)\cap S^{2k-1}_\epsilon$ for the link. For $k\ge3$ it is a smooth closed manifold of real dimension $2k-3$. The construction retains the degrees and the independent variables. Lower coefficients and integer index labels disappear, so recovering an arithmetic hole such as 61 requires the original polynomial.

**PROVED using the classical Brieskorn–Pham monodromy formula.** Let $\mu_D=\prod_i(d_i-1)$. Let $\Delta_D(t)$ be the characteristic polynomial of monodromy on the middle reduced homology of the Milnor fibre, and let $b(D)$ be the multiplicity of $t-1$. If $m$ is divisible by every $d_i$, then

$$
 \Delta_{D,m}(t)=\frac{(t^m-1)^{\mu_D}}{\Delta_D(t)},\qquad
 b(D,m)=\mu_D-b(D).
$$

To prove this, take the eigenvalues with multiplicity. They are the products of one nontrivial $d_i$-th root of unity per coordinate. Their exponents have unreduced weights $\sum_i j_i/d_i$, with $1\le j_i<d_i$. The minimum weight is exactly the arithmetic exponent $E(D)$. A weight contributes to $b(D)$ precisely when it is an integer. After adjoining $m$, each old eigenvalue $\lambda$ is multiplied by all the nontrivial $m$-th roots. Since $\lambda^m=1$, this yields every $m$-th root once except $\lambda$ itself. Multiplication over the old spectrum gives the identity. The divisibility hypothesis matters. For $D=(2,3)$ and $m=5$, $b(D,5)=0$, whereas $\mu_D-b(D)=2$.

The geometric monodromy is finite order by diagonal rotation. The Milnor fibration sequence and Alexander duality therefore give

$$
 b_{k-2}(L_D;\mathbb Q)=b_{k-1}(L_D;\mathbb Q)=b(D)\qquad(k\ge3).
$$

Here monodromy acts on Milnor-fibre homology in degree $k-1$. Its invariant and coinvariant spaces have dimension $b(D)$. This index shift accounts for the two middle Betti numbers of the link. [Maxim, Theorem 2.19 and Remark 2.20](https://people.math.wisc.edu/~lmaxim/vanishing.pdf#page=8)

| Ranks $D$ | $E(D)$ | Milnor number $\mu_D$ | Invariant rank $b(D)$ | Link consequence |
|---|---:|---:|---:|---|
| $2,3$ | $5/6$ | 2 | 0 | Initial eigenvalues $e^{\pm\pi i/3}$ |
| $2,3,6$ | 1 | 10 | 2 | Three-manifold with $b_1=2$ |
| $2,3,6,18$ | $19/18$ | 170 | 8 | Five-manifold with $b_2=8$ |
| $2,3,6,18,36$ | $13/12$ | 5950 | 162 | Seven-manifold with $b_3=162$ |

**Two distinct five-manifolds from the same arithmetic input.** Tying a collection of indices replaces their summands by a single polynomial in the common variable. Its degree is the largest tied rank. Its leading coefficient is positive, so the weighted leading link follows the same rule with that one rank. Tying **18 and 36** gives $D'=(2,3,6,36)$, hence $E'=37/36$ and $b_2=10-2=8$. Tying **6 and 18** gives $D''=(2,3,18,36)$, hence $E''=11/12$. Now $\mu_{2,3,18}=34$ and $b(2,3,18)=2$, so $b_2=34-2=32$. These two links cannot be homotopy equivalent. Dimension 5 belongs to the smooth-sphere list, but the nonzero second homology puts both links outside the homotopy-sphere hypothesis. On the arithmetic side, the second tie forces density-zero support and the first passes the tuple-count threshold. [Earlier arithmetic synchronization result](../simplex_tournament_mod18_20261205/VITALI-OBSERVERS-AND-RANK36.md)

## The first resonance at the flat triangle

**PROVED.** In the entire family $D=(2,3,q)$, $q\ge3$, one has $b_1(L_D)=2$ precisely when $6\mid q$, and $b_1=0$ otherwise. For $6\nmid q$, the order of the finite group $H_1(L_D;\mathbb Z)$ is

$$
                    4\sin^2(\pi q/6).
$$

Indeed the two old eigenvalues are $\lambda=e^{\pi i/3}$ and its conjugate. A nontrivial $q$-th root cancels either one exactly when $6\mid q$. In the other cases $|H_1|=|\Delta_D(1)|$ by the integral Milnor sequence. For each old eigenvalue, the product of $1-\lambda\zeta_q^j$ over $1\le j<q$ is $(1-\lambda^q)/(1-\lambda)$. The two conjugate factors give the formula since $|1-\lambda|=1$.

Thus the three spherical cases $q=3,4,5$ have first homology of orders $4,3,1$. At $q=5$ the link is the Poincaré homology sphere $S^3/(2I)$, whose fundamental group is the binary icosahedral group of order 120. This is a direct appearance of Platonic symmetry in the leading form of a simplex representation polynomial. The fundamental group obstructs a homotopy equivalence with $S^3$. At $q=6$ the minimum weight first reaches 1 and the first Betti number jumps to 2. Beyond that boundary the Betti number recurs with period six, although the tuple exponent decreases strictly. The residue of the full spectrum carries the information that curvature alone loses. [Maxim, Example 2.22](https://people.math.wisc.edu/~lmaxim/vanishing.pdf#page=9)

For the finite arithmetic claims at 61 and 117 and the multiplicity recurrence, this standalone check uses only the Python standard library. Its arithmetic universe is all index tuples up to height 117, and its spectral universe is the complete rectangular set of nontrivial roots for each displayed rank profile.

~~~bash
python3 - <<'PY'
from itertools import count, product, takewhile
from math import comb, lcm

def shelf(d):
    return list(takewhile(lambda x: x <= 117,
                          (comb(i+d-1, d) for i in count(0))))

base = {sum(x) for x in product(*(shelf(d) for d in (2, 3, 6)))}
assert set(range(61)) <= base and 61 not in base and 117 not in base
assert 115 in base and [sum(x) for x in zip(shelf(18), shelf(36))] == [0, 2, 56]

for ranks, expected in [((2,3),0), ((2,3,6),2), ((2,3,6,18),8),
                        ((2,3,6,18,36),162), ((2,3,6,36),8), ((2,3,18,36),32)]:
    period = lcm(*ranks)
    weights = [period//d for d in ranks]
    phases = (sum(a*w for a,w in zip(indices, weights))
              for indices in product(*(range(1, d) for d in ranks)))
    assert sum(phase % period == 0 for phase in phases) == expected
print("Small heights and all six phase multiplicities agree.")
PY
~~~
