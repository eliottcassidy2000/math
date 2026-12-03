# Which longer decompositions come from gluing pairs?

**PROVED.** Two summands representing an integer have complementary values. Two factors representing an integer have complementary prime-valuation vectors. In either setting the polytope of genuine pairs is a unimodular simplex, even when the polytope of longer representations has strictly larger dimension. The rank of a single matrix measures the difference. The distinction matters already for Goldbach pairs at 16, and for the first two unequal octahedral pairs it takes **686 summands** to expose it.

## A normal form for the part of a representation left over after pairing

Fix an atom alphabet in a free abelian group, with distinct atoms represented by distinct vectors. For a fixed target $w$ use only atoms appearing in some pair with sum $w$. Assume this is a finite nonempty set. Every such atom $a$ is paired uniquely with $w-a$. List the $m$ two-element orbits as $(a_i,b_i)$ and put $\delta=1$ if the central atom $w/2$ exists, zero otherwise. The geometric space has one coordinate for the **multiplicity of each atom**. Define the matrix $D$ with columns $b_i-a_i$. There are $m+\delta$ unordered pair types.

The convex hull $\Delta$ of their multiplicity vectors is a simplex of dimension $m+\delta-1$. Each pair has disjoint support from every other pair. For an integral point in $k\Delta$, the coefficient of each noncentral pair is its multiplicity at the first atom of that pair. The central coefficient, if any, is $k$ minus the others. Hence every coefficient is integral, even with the central vertex $2e_{w/2}$. These barycentric coordinates identify the affine lattice of $\Delta$ with the standard simplex lattice. Consequently every integral point of $k\Delta$ glues from $k$ pairs in a unique way up to permutation of the pairs.

Now let $C(k)$ count **all** multisets of $2k$ eligible atoms with sum $kw$. Write $z_i=x_{b_i}-x_{a_i}$ for their signed multiplicity differences. Subtracting $(w/2)\sum_a x_a$ from the value equation gives $Dz=0$. Cancel all available complementary pairs. This leaves $|z_i|$ copies of whichever atom is in excess at each noncentral pair. If a midpoint is available, keep one midpoint precisely when $\|z\|_1$ is odd. This is the unique remaining multiset. Without a midpoint only the even-norm kernel vectors are admissible.

Set $h(z)=\lceil\|z\|_1/2\rceil$. The remaining multiset uses $2h(z)$ atoms. Conversely every admissible $z\in\ker_{\mathbb Z}D$ yields one such multiset by this prescription, and all representations with that $z$ are obtained by adding arbitrary complementary pairs. Thus
$$
C(k)=\sum_{\substack{z\ \mathrm{admissible}\\h(z)\le k}}
\binom{k-h(z)+m+\delta-1}{m+\delta-1}.
$$
The summand $z=0$ counts exactly the pairable multisets. If the columns of $D$ are rationally independent, these exhaust every level. If dependent, a nonzero integer relation exists and doubling it always supplies an even-norm relation. Some level then fails to glue. The first failure is precisely $\min_{z\ne0}h(z)$ over admissible kernel vectors.

The full real polytope at level one has dimension $2m+\delta-1-\operatorname{rank}D$. Its equations are one length equation and $\operatorname{rank}D$ independent difference equations. Averaging all pair vertices gives a feasible vector positive in every coordinate, so no nonnegativity condition lowers that dimension. The codimension of the pair simplex inside it is $m-\operatorname{rank}D$. The simplex is its intersection with the fixed subspace of the reflection exchanging every complementary pair. When its codimension is positive it passes through the relative interior and cannot be a face. This also controls the fraction of pairable configurations at large $k$, which is $\Theta(k^{-(m-\operatorname{rank}D)})$. Indeed the integer kernel has rank $m-\operatorname{rank}D$, and the admissibility condition restricts it by index at most two. Its points in an $\ell^1$-ball of radius $k$ number $\Theta(k^{m-\operatorname{rank}D})$ by comparison with boxes in a lattice basis. Taking $h(z)\le k/2$ gives the matching lower bound in the displayed sum. All these counts use the alphabet inherited from the original pair fibre. Introducing other atoms at higher levels is a separate operation.

## Goldbach, Fibonacci numbers, and positive figurate numbers

For ordinary addition $D$ has one row. Thus **at most one noncentral pair** is necessary and sufficient for gluing at every level. If there are exactly two noncentral pairs, no midpoint, and positive gap lengths $d_1,d_2$, put $L=(d_1+d_2)/\gcd(d_1,d_2)$. The primitive relation has coordinates $(d_2,-d_1)/\gcd(d_1,d_2)$. Its shortest admissible multiple gives the exact first defective level
$$ k_*=\frac{L}{\gcd(L,2)}. $$
At that level there are exactly two nonpairable multisets, exchanged by reflecting every atom. At arbitrary level the additional count is $2\sum_{j=1}^{\lfloor k/k_*\rfloor}(k-jk_*+1)$.

* **Goldbach.** The earliest even target with two noncentral prime pairs is $16=3+13=5+11$. The first failure is at level four: three copies of 13 and five of 5 give 64 with no pair summing to 16. The first even target failing already at level two is 24. The four eligible primes $19,7,11,11$ total 48 and no two sum to 24. Exact enumeration up to those targets verifies minimality. The existence or size of the prime pair fibre at other targets is an independent arithmetic question. [Prior Goldbach and signed-lane distinctions](../signed_collatz_twin_goldbach_20261203/README.md)
* **Fibonacci.** Use distinct Fibonacci *values* $1,2,3,5,\ldots$, allowing multiplicity in a representation. Every target has at most one representation by two *different* Fibonacci numbers. If the indices are nonadjacent the pair is the unique Zeckendorf expansion; adjacent indices sum to a singleton Fibonacci number, and that number has a unique adjacent pair. For clarity, uniqueness follows since the sums of nonadjacent choices from $F_2=1,\ldots,F_j$ run through $[0,F_{j+1}-1]$ exactly once: split according to whether $F_j$ is present. A repeated pair $2F_i$ supplies a midpoint. For $i\ge4$ its alternative is $F_{i+1}+F_{i-2}$, and $2\cdot2=3+1$. Therefore the entire eligible Fibonacci two-sum fibre glues correctly at **every** level. Requiring distinct, nonadjacent indices for a canonical representation would instead impose an additional constraint on the longer multisets. [Earlier Zeckendorf support geometry](../session165_geometry_representation_20261103/geometric_carry/STRONG_ZECKENDORF.md)

**FINITE-EXACT first targets; PROVED first levels.** Here the index of each figurate sequence starts at one, excluding zero. The checker enumerates all its positive terms up to the stated target, all unequal pairs among them, and tests the midpoint. Each first collision has exactly the two indicated pairs and no midpoint.

| Positive atoms | First target with two noncentral pairs | Pairs | First defective level $k_*$ |
|---|---:|---|---:|
| Triangular numbers | 16 | $(1,15),(6,10)$ | 9 |
| Squares | 65 | $(1,64),(16,49)$ | 16 |
| Tetrahedral numbers | 140 | $(20,120),(56,84)$ | 16 |
| Octahedral numbers | 490 | $(1,489),(146,344)$ | **343** |
| Cubes | 1,729 | $(1,1728),(729,1000)$ | 999 |

For the octahedral example the reduced gap lengths are 244 and 99. The primitive relation has odd norm 343, so the even length requirement doubles it. At level 343, 198 copies of 489 and 488 copies of 146 total $343\cdot490$ with no pair summing to 490. Every permitted multiset at every smaller level is assembled from the two original pairs. This answers a pairing question on four specified positive octahedral atoms. Pollock's coverage question allows all octahedral atoms and asks about the fewest terms.

## Square pairs can hide a failure for arbitrarily many levels

**PROVED.** Fix the alphabet of positive squares. For each prime $p\equiv1\pmod4$, write $p=a^2+b^2$ with $a,b>0$. At target $N=p^3$ exactly four square values occur in the pair fibre. Among multisets of those four atoms, the first level at which gluing fails is
$$
k_*=\frac{p^2+\lvert p^2-16a^2b^2\rvert}{2}\ \ge\ \frac{p^2+1}{2}.
$$
Consequently testing any fixed number of levels misses some square targets with a gluing failure.

Let $\pi=a+ib$. In the Gaussian integers $p=\pi\bar\pi$ has two nonassociate prime factors. Every Gaussian integer of norm $p^3$ is, up to a unit, $\pi^j\bar\pi^{3-j}$ with $0\le j\le3$. Conjugation identifies $j$ with $3-j$. This leaves two inequivalent representations of $p^3$ by squares, obtained from $p\pi$ and $\pi^3$. Their coordinates are nonzero because $p^3$ is nonsquare and have distinct absolute values because $p^3$ is odd. Each orbit under units and conjugation therefore gives one unordered pair of distinct positive squares. [Conrad and Landesman, *Math 154: Algebraic Number Theory*, §§2–3](https://math.stanford.edu/~conrad/154Page/handouts/undergraduate-number-theory.pdf#page=14)

For $z=x+iy$, the gap between the two square values is $|\operatorname{Re}(z^2)|$. Set $u=a^2-b^2$ and $v=2ab$. Then $\pi^2=u+iv$ and $u^2+v^2=p^2$. The gaps for the two orbits are
$$
|u|p^2,\qquad |\operatorname{Re}((u+iv)^3)|=|u|\,|p^2-16a^2b^2|.
$$
The two factors remaining after division by $|u|$ are odd and coprime, since $p\nmid 2ab$. The primitive relation thus has even norm, and the two-gap formula above yields $k_*$. There are infinitely many such primes. For any finite list, take its product $P$. Every prime divisor of $(2P)^2+1$ is new and admits an element $2P$ of order four, so it is $1\bmod4$.

At $N=125$, the pairs $(4,121),(25,100)$ give reduced gaps $39,25$. The first failure has 64 atoms: 25 copies of 121 and 39 copies of 25 have total $4{,}000=32\cdot125$. For $p=13,17,29$, the first failing levels are respectively $288,161,800$. The lower bound grows along the primes even though consecutive levels in this list can decrease.

## Exactly which multiplicative fibres glue

**PROVED.** Use the positive divisors of $M>1$ as factors and take their prime-valuation vectors, so multiplication becomes vector addition with target $w=\nu(M)$. Complementary factors are $a$ and $M/a$. A test at the single level $k=2$ decides the all-level gluing question for either of the following full alphabets. Letters $p,q,r,s$ denote distinct primes.

| Allowed factors | Complete list of $M$ for which every $2k$ factors of product $M^k$ split into $k$ pairs of product $M$ |
|---|---|
| Proper nontrivial divisors, $1<d<M$ | $p,p^2,p^3,p^4,pq,p^2q,pqr$ |
| All divisors, including $1,M$ | $p,p^2,pq$ |

For a prime $M$ the proper-factor statement is vacuous. With proper factors the number of noncentral pairs is $m=(\tau(M)-2-[M\text{ square}])/2$. The prime-valuation vectors lie in rank $\omega(M)$. For rank at least four one has $2^{r-1}-1>r$ at $r=\omega(M)$, and increasing an exponent cannot decrease $m$. In rank three the bound allows only squarefree $pqr$. The three columns, up to sign and row order, form $J-2I$ in dimension three and are independent. In rank two the bound permits $pq$ and $p^2q$ only; at $p^2q$ the columns can be taken as $(0,1)$ and $(2,-1)$, which are independent. Rank one permits exponents up to four. With units add the pair $(1,M)$, increasing $m$ by one. The remaining exceptional rank-two matrix for $pq$ has independent columns $(1,1),(1,-1)$. This proves the lists by the rank criterion.

To prove four factors suffice to expose every failure, the table below gives four factors of $M^2$ with no two of product $M$ at each divisibility-minimal excluded exponent pattern.

| Alphabet | $M$ | Four factors of $M^2$ |
|---|---|---|
| Proper | $p^5$ | $p,p^3,p^3,p^3$ |
| Proper | $p^3q$ | $p,pq,pq,p^3$ |
| Proper | $p^2q^2$ | $p,pq,q^2,p^2q$ |
| Proper | $p^2qr$ | $p,pq,qr,p^2r$ |
| Proper | $pqrs$ | $p,qr,qs,prs$ |
| All divisors | $p^3$ | $1,p^2,p^2,p^2$ |
| All divisors | $p^2q$ | $1,pq,pq,p^2$ |
| All divisors | $pqr$ | $1,pq,pr,qr$ |

Every excluded integer is a multiple of one listed pattern, up to renaming primes. If $a\le b\le c\le d$ give a four-factor failure at $M$, then $ab<M<cd$ since $abcd=M^2$ and no pair has product $M$. At $ML$ take $a,b,Lc,Ld$. All are allowed divisors and their product is $(ML)^2$. A mixed pair of product $ML$ would already have paired at $M$, and the two unmixed products lie strictly on opposite sides of $ML$. Hence the failure lifts to every multiple. This yields a uniform four-factor test even though the additive figurate example above first fails at 686 terms.

Reproduce the small Goldbach counts, the first five positive figurate collisions, the Gaussian formula against direct square-pair enumeration for every $p\equiv1\bmod4$ below 100, and the four-factor tests for every $2\le M\le400$ with **python3 -B gluing_check.py** in this directory. [Checker](gluing_check.py)
