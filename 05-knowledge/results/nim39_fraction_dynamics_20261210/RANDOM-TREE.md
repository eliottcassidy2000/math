# The random dyadic benchmark for losing planes has an exact variance

Every Collatz parity code in this packet preserves dyadic distance. This alone forces more four-coin planes to survive than the top-bit examples account for. A random automorphism of the binary prefix tree gives a benchmark in which the same terminal pairwise agreement that determines the four-coin game also determines the survival probability of a specified plane. [Four-coin value formula](FOUR-COINS.md) · [Ordinary Collatz upper bound](PARITY-ENERGY.md)

Let $N=2^h$ and, for a permutation $F$ on the binary addresses, put
$$
 p_h(F)=\Pr(F(x)\oplus F(y)\oplus F(z)\oplus F(x\oplus y\oplus z)=0)
$$
under independent uniform $x,y,z$. This count includes degeneracies. Write $e_h=3/N-2/N^2$ for the probability that the four addresses are not all distinct.

**PROVED.** Every dyadic isometry satisfies $p_h(F)\ge(h+2)/N$ for $h\ge2$. Write the test as a collision between two independent values of $F(x)\oplus F(x\oplus d)$ conditional on a uniform difference $d$. For $d=0$ it always succeeds. At valuation $v_2(d)=j$ there are exactly $N/2^{j+1}$ eligible output differences by the isometry property. By Cauchy–Schwarz the collision probability is at least $2^{j+1}/N$. There are $N/2^{j+1}$ inputs $d$ of that valuation, giving a contribution $1/N$ per level to $p_h$. At $j=0$, every derivative count is a multiple of four: $x,x\oplus d,x\oplus N/2,x\oplus d\oplus N/2$ give the same output difference, since every dyadic isometry commutes with the top-bit flip. Consequently at most $N/4$ output differences occur there, improving this level by one more $1/N$. Subtract $e_h$ and divide by $1-e_h$ for the bound on uniformly sampled distinct affine planes. This also holds for every ordinary-affine input section of the Collatz code.

**PROVED.** Choose a Haar-random binary tree automorphism by making the two-child swaps at each node independent fair bits; use its compatible restrictions at every depth. Then
$$
 \mathbb E p_h=\frac{3(h-1)}{2^h}+\frac4{4^h},\qquad
 2^h p_h-3(h-1)-4/2^h\longrightarrow M_\infty
$$
almost surely and in mean square, with $\mathbb E M_\infty=0$ and $\operatorname{Var}M_\infty=32/7$.

For an individual plane $P$, let $r=1+\max_{x\ne y\in P}v_2(x-y)$. At a level $j<r$ all residue classes of the four points have even multiplicity, since they have zero XOR and have not all separated. The swap bits therefore cancel. At each $r\le j<h$ four independent node bits enter, yielding one independent parity constraint. The survival probability of this plane is $2^{-(h-r)}$. This gives the same $r$ that controls negation of the low bits in the Welter value, now for a geometric probability.

For the mean and variance, write any compatible lift as
$$
 F_{h+1}(x+Nb)=F_h(x)+N\big(b\oplus c_h(x)\big),\qquad 0\le x<N.
$$
Let $\mathcal S_h$ be the set of unordered surviving planes at depth $h$. Each contributes 24 triples, whereas a degenerate triple automatically survives after any lift. Counting upper-bit extensions gives the exact deterministic identity
$$
 p_{h+1}=\tfrac12(p_h+e_h)
         +\frac{12}{N^3}\sum_{P\in\mathcal S_h}(-1)^{\sum_{x\in P}c_h(x)} .
$$
In the random model the characters in the last sum are centered and pairwise orthogonal conditional on $F_h$, since distinct planes have distinct subsets of node bits. The initial value $p_0=1$ and the mean recursion yield the displayed expectation. Therefore $M_h=N(p_h-\mathbb E p_h)$ is a martingale. Its conditional increment variance is
$$
 \frac{576|\mathcal S_h|}{N^4}=\frac{24(p_h-e_h)}N .
$$
The sum of its expected increment variances over $h\ge1$ equals
$\sum_{h\ge1}(72(h-2)/4^h+144/8^h)=32/7$. The $L^2$ martingale convergence theorem gives both claims.

**OPEN for classical Collatz.** For the deterministic code $c_h(x)=T^h(x)\bmod2$ on the low representatives. Proving that the cumulative signed-plane contributions $\sum_{j<h}(24/2^{2j})\sum_{P\in\mathcal S_j}(-1)^{\sum_{x\in P}c_j(x)}$ are $o(h)$ would give $p_h\sim3h/2^h$. The identity specifies both the cancellations required and the exact next parity bit on which to test them. The proven lower bound and the exponential upper bounds for the arithmetic map leave room between these rates. The random result supplies a baseline, without making an independence assumption about Collatz.

Reproduce the arithmetic counts with `section_search --ordinary 1 21` after compiling the program as in [the exhaustive search note](SECTION-SEARCH.md). The ordinary mode evaluates the single native code at each depth; the all-section maximum is a separate, substantially larger computation.

## Forecasts frozen with depths 12 and 20 available

**OPEN; numerical forecasts.** Before reading the full 13-bit section census and the 21-bit ordinary count, the completed section maxima at 10, 11 and 12 are $36,334,528$, $170,877,632$ and $788,499,904$ in unnormalized units. The ordinary centered quantities $2^hp_h-3(h-1)-4/2^h$ at depths 16 through 20 are approximately $3.03551,3.66410,4.31333,4.97239,5.63464$. These are two different experiments.

* I predict the 13-bit section maximum will lie between $3.49$ and $3.70$ billion, with exactly one maximizing equivalence class. I also predict that at least one maximizing ordinary-affine input section will reduce to a 12-bit maximizer. The complete orbit search can decide all three assertions.
* I predict the next ordinary centered increment will lie in $(0.64,0.70)$. The stronger proposed asymptotic $2^hp_h/h\to11/3$ extrapolates the late observed slope. A persistent nonzero centered increment would separate the native clock from the random-tree coefficient 3; one more tick cannot decide the limit.
* A mechanism worth testing is whether the excess comes from one bounded collection of low-bit difference classes or accumulates across valuations. For a fixed depth the derivative histogram can be stratified by $v_2(d)$ without changing the observable. Long-term constants need estimates on these strata that are uniform in the depth.
