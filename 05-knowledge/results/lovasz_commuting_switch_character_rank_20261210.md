# An exponential witness bound for composite commuting Hamilton switches

**Result.** In the [commuting-orbit switching model](https://github.com/eliottcassidy2000/math/blob/e858955616c49df77e9839a40471bdc54340909f/05-knowledge/results/cauchy_lovasz_composite_commuting_orbit_witness_bound_20261210.md), if any choice escapes the specified voltage subgroup and the orbit order has $r$ distinct prime factors, at most **$2^{r+1}-1$ switches** suffice. They can be taken from any successful choice with the same alternatives. For $r=1,2,3,4$ the general bounds are 3, 7, 15, 31. This replaces the earlier double-exponential recurrence; the [exact bounds for orbit orders with primes 2 and p](https://github.com/eliottcassidy2000/math/blob/a0f55090f5a92516beec83937f03a1d3ec3ca14e/05-knowledge/results/gauss_lovasz_even_two_prime_exact_switch_radius_20261210.md) are stronger in that subclass. This is a structured result within the [Lovász program](https://conjectures.io/problems/fulloldproblemscatalog-lovaszhamiltonpath-conjecture), not a solution of the whole conjecture.

## 1. The ordered-prefix argument

**Mixed-group lemma.** Let $b_j$ be a nonzero target in an abelian group $G_j$, for $1\le j\le c$. Every sequence of $2^c$ vectors in $\prod_jG_j$ has a nonempty *contiguous interval* whose sum misses every target (in its corresponding coordinate). The number $2^c$ is best possible for arbitrary abelian groups.

Indeed, pass in each group to the finitely generated subgroup spanned by the moves and the target. Choose a complex unitary character $\chi_j$ with $\chi_j(b_j)\ne1$, possible by the structure theorem for finitely generated abelian groups. Write $s_0,\ldots,s_N$ for the prefixes and take
$$
M_{uv}=\prod_{j=1}^c\big(\chi_j(s_{v,j})\chi_j(s_{u,j})^{-1}-\chi_j(b_j)\big).
$$
Each factor matrix is an outer product minus a constant matrix and has rank at most two. Expanding the entrywise product gives at most $2^c$ outer products. Its diagonal is the same nonzero constant at every index. If all nonempty intervals hit some target, every entry strictly above the diagonal is zero. Then $M$ has rank $N+1$, so $N\le 2^c-1$.

Sharpness uses $G_j=\mathbb Z/2^j$, $b_j=2^{j-1}$ and $2^c-1$ identical all-one moves: every nonempty subset of size $k$ hits the target in coordinate $v_2(k)+1$. In particular the proof does not need a common field characteristic, and the sharpness is not confined to intervals. This example does **not** use distinct prime characteristics, so it does not establish sharpness of the Hamilton bound.

## 2. Switches and certificates

Reduce the abelian voltage group by the target subgroup $H$, so the base voltage is zero. For an arbitrary successful subset $S$, denote its nonzero voltage by $V$ and its unit return by $u=1+\sum_{i\in S} a_i\bmod m$. In the deletion view the forbidden targets are $V$ and $u\bmod p$ for every prime $p\mid m$, all nonzero. Apply the lemma to the moves in any order, with coordinates their reduced voltages and their exponents modulo those primes.

If at least $2^{r+1}$ switches remain, the first $2^{r+1}$ contain a nonempty interval whose deletion preserves both conditions. Deleting all moves could not pass because that deletion would hit $V$. Iterate, computing fresh targets after every deletion. Equivalently, an inclusion-minimal choice already has at most $2^{r+1}-1$ moves. To obtain the smaller witness there is no need to evaluate characters or matrix ranks: scan pairs of prefixes and check the original modular and voltage data. This finds an interval in at most $\binom{2^{r+1}+1}{2}$ such checks per deletion, independent of total orbit count for each scan.

As lower-bound controls, exact scans over all unit steps $a\bmod m$ in the uniform-step, odd-$m$, mark-one Cayley family give:

| Primes | $m$ | One unit step $a$ | Largest minimum in this family for this $m$ |
|---|---:|---:|---:|
| 3 | 3 | 2 | 3 |
| 3,5 | 15 | 8 | 5 |
| 3,5,7 | 105 | 53 | 9 |
| 3,5,7,11 | 1155 | 326 | 11 |
| 3,5,7,11,13 | 15015 | 6628 | 19 |

Replay: for each $a$ from 1 through $m-1$ with $\gcd(a,m)=1$, start at $k=1$ and advance by 2 while $\gcd(1+ak,m)>1$; keep the largest first success. For the maximizing $a$, take exactly that many orbit switches available, realize the two steps $1,1+ka$ on the base cyclic group of order $km$, and mark the second step by 1 in $\mathbb Z/2$. The coprimality of $a$ makes the alternative a full cycle on each orbit. These are optimizations only inside the stated uniform family, not among all voltage assignments and exponent patterns.

## 3. Ordered nonabelian voltage variant

This also works for an **ordered word model**: keep the same additive exponent tests, but let the voltage of chosen switches be their fixed-order product in a group $G$, with the goal of a product other than the identity. No claim is made that arbitrary noncommuting graph lifts have this ordered word description.

Take an initially successful word of product $W$, and let $P_i$ be its group prefixes. Deleting the interval after $i$ up to $j$ leaves product $P_iP_j^{-1}W$. If a representation $\rho$ of degree $D$ satisfies $\rho(W)\ne I$, pick a row $\ell$ and column $v$ with $\ell(\rho(W)-I)v\ne0$. Use the matrix factor
$$
K_{ij}=\ell\,\rho(P_i)\rho(P_j)^{-1}\rho(W)v-\ell v .
$$
It has rank at most $D+1$, a nonzero diagonal, and vanishes when the remaining product is identity. Multiply entrywise by the $r$ rank-two modular factors. A word minimal among choices whose **image under $\rho$** is nonidentity has at most $2^r(D+1)-1$ letters, by the same triangular rank argument. In iterating deletions the scan must test that the remaining **image** is nonidentity; this is exactly the sufficient condition read by nonzero $K_{ij}$. In particular an abelianization that kills a central voltage is not an admissible detector for that voltage. A faithful representation always suffices for a finite group, though using a smaller detector can make the bound appreciably better.

## Archive crossovers

* [March's near-transitive tournament portal](https://github.com/eliottcassidy2000/math/commit/61e2b97fdf6070ce0987efcefa9ad745787237b5) separated a cover's actual monodromy from its skeleton; here the voltage is an independent final coordinate, not another numerical exponent.
* [July's parity obstruction in self-converse tournament covers](https://github.com/eliottcassidy2000/math/commit/fc7d2208b270af14c28682a668254b52ea2bbf4f) suggested measuring a rank obstruction rather than counting all combinatorial outcomes.
* [July's Fourier audit of balanced overlap relations](https://github.com/eliottcassidy2000/math/commit/367a7644bc1ac3011f9877646a19e1575595d098) suggested factoring differences into separate frequency readouts. The upper-triangular prefix order is what turns that factorization into a bound.
* [The recent tame-conductor discussion](https://github.com/eliottcassidy2000/math/blob/0e8553840cf0ab86ca64e6deb2a54883f07824ca/05-knowledge/results/fermat_actual_habiro_plucker_conductor_row_spaces_20261210.md) motivated keeping higher-dimensional detectors available when a central element is invisible to characters.

A remaining concrete target is the distinct-prime minimum-witness problem, especially the unspecialized two-odd-prime case (general upper bound 7; lower bound 5 already in the uniform family).
