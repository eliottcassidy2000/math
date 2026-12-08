# Vitali, Hall, and the two axes of shell cancellation

Starting point: [the Gaussian shell metagraph](../gauss_disk_two_metagraphs_20261208/README.md) has a **radial axis** (squared norm) and a **relational axis** (named conjugate-prime transfers inside a circle). A good pairing is a vertical transport that commutes with at least some horizontal moves. Taking “fitali” as Vitali, I tested a cover of local intervals, a measurable-selector analogy, and a capacitated matching. Only the last controls cancellation; the useful part of the other analogies is the warning about forgotten joint addresses.

## 1. A real obstruction: deficit shells are empty

Write r_2(n) for the number of Gaussian lattice points of norm n>0. A representable shell contributes a positive multiple of 4, hence r_2(n)>pi. Every unrepresented shell contributes r_2(n)-pi=-pi. So one cannot pair actual Gaussian points in surplus shells with actual Gaussian points in deficit shells. There are none on the receiving side. A template of **virtual** ports on the deficit side is necessary to ask for preservation of prime transfers. One must state how that template receives its mass.

A second obstruction is quantitative. If a source and a distinct receiving shell are both required to carry the prime moves with exponents e_p at the same named primes, their norms are both divisible by D=product p^{e_p}. Hence every such pairing travels at least D in squared radius. At a shell n with all of n carried by split primes, preserving the full roster is impossible at any sublinear scale. More generally if a pairing travels at most h, the retained prime powers can have product at most h; for split-only n this means releasing at least log(n/h) of the log of the prime product. In particular at the conjectural Hardy scale h=n^(1/4+epsilon) this strong literal model has to release at least (3/4-epsilon)log n. This is about exact same prime labels, not about preserving a coarser signature of their moves.

At n=1105 every prime label belongs to the three-bit cube. Keeping all three makes the nearest deficit of that exact type 3315: the next multiple 2210 is still represented (multiplication by 1+i supplies a bijection), and 3315 has the inert factor 3 at odd exponent. The obstruction is spacing, not failure to find a clever preferred matching.

## 2. A positive theorem with a fixed named prime bank

Let P be any finite bank of split rational primes (p=1 mod 4), M=product p, and rho=product(1-1/p). Set
\[
a(n)=r_2(n)\,1_{(n,M)=1},\quad
b(n)=\pi\rho\,1_{(n,M)=1}.
\]
For a chosen exponent vector e_p>=0, put D=product p^{e_p}. At physical shell Dn with (n,M)=1 every point has a unique residual Gaussian point of norm n and a box coordinate j_p in {0,...,e_p}. This follows by stripping the two Gaussian primes above each p. One residual point carries one full copy of the named box. The two sides of the signed packet ledger are
\[
\alpha(n)=(a(n)-b(n))_+,\qquad \beta(n)=(b(n)-a(n))_+.
\]
Place deficit mass on virtual copies of that very same box, not on new Gaussian points. Equal weights on each normalized box coordinate make a coupling of packets lift by identity on j. It then commutes with **every** named transfer, and with every square of such transfers. The source/receiver densities are not chosen by averaging the observed error: the density calculation below forces this reference per coprime integer.

Define N_*(X)=sum_{1<=n<=X}r_2(n) (the origin is excluded) and E(X)=N_*(X)-pi X. Write S_p f(X)=f(X/p). Excluding Gaussian divisibility by both pi_p and conjugate(pi_p) is inclusion–exclusion of two ideal sublattices. Each ideal of norm p is a scaled rotated copy of the full Gaussian lattice, and their intersection is the lattice pZ[i] of index p^2. Across primes these conditions multiply. Hence
\[
\sum_{n\le X}a(n)=\prod_{p\in P}(1-S_p)^2 N_*(X)
=\pi\rho^2X+E_P(X).
\]
Here E_P=product(1-S_p)^2 E. Elementary inclusion–exclusion gives sum_{n<=X}b(n)=pi rho^2 X+O(pi rho 2^{|P|}). Thus the cumulative packet surplus-minus-deficit is E_P(X)+O_P(1). At a fixed bank, for every theta>0,
\[
E(X)=O(X^\theta)\quad\Longleftrightarrow\quad E_P(X)=O(X^\theta).
\]
One direction is the finite filter; the other is the convergent inverse
\[
E(X)=\sum_{(k_p)\ge0}\Big(\prod_p(k_p+1)\Big)\,
        E_P\big(X/\prod_p p^{k_p}\big).
\]
The Neumann series is valid in the weighted sup norm for a function bounded by C X^theta on all X>0, since the norm of S_p is at most p^{-theta}. The stated equivalence for theta>=1 also follows by bounding E_P linearly near zero and using any positive exponent <=1 there; only 0<theta<1 matters below. The origin subtraction avoids a spurious jump at zero. For 0<theta<1 the forward constant inflates by at most product(1+p^{-theta})^2 and the inverse by at most product(1-p^{-theta})^{-2}.

## 3. Nonconstructive transport, and the exact missing inequality

**Theorem (fixed-bank packet transport).** For any finite P and 0<theta<1, a fractional pairing of alpha with beta exists over the positive integers with displacement O_P((1+n)^theta) from source norm n in residual units if and only if E(X)=O(X^theta). The pairing preserves the whole named P-box at any fixed exponent vector e when lifted to physical radii. For physical squared norm X=Dn the bound is O_P(D^{1-theta}X^theta), with an adjusted constant at the origin. In particular the elementary O(sqrt X) Gauss bound gives an unconditional pairing of range O_P(sqrt(D X)), preserving every move in any fixed box.

Proof. Let A(X),B(X) be cumulative alpha,beta. Each deficit atom has mass at most c=pi rho. Every n=3 mod 4 coprime to M is empty, so throughout the positive axis
\[
\beta(I)\ \ge\ (\pi\rho^2/4)\,|I|-O_P(1)
\]
for intervals I, by inclusion–exclusion in that congruence class. Both cumulative masses therefore tend to infinity when their difference is O(X^theta). If |A(X)-B(X)|=O(X^theta), match equal cumulative mass ranks. For an atom at n the ranks range from A(n-) to A(n); both are within O((1+n)^theta) of B(n), since alpha and beta have disjoint supports. The uniform interval lower bound for beta ensures that every such rank is realized within O_P((1+n)^theta) in either direction, truncating at the origin when necessary. Pair rank intervals by Lebesgue overlap; this is an existence proof with fractional packets. It needs neither choice of a representative in each orbit nor a separate greedy choice of neighbours.

Conversely if such a pairing exists, mass crossing a cut at X can only have its deficit endpoint within O_P((1+X)^theta) of the cut. For far above X this follows from sublinearity: a source n>X crossing the cut must have n-X<=C(1+n)^theta and hence n=O(1+X). The deficit atoms have bounded mass per site, so the absolute net crossing is O((1+X)^theta). It equals A(X)-B(X). Apply the filter equivalence. The unmarked elementary estimate follows by attaching one centered unit square to each lattice point, bounding the symmetric difference by an annulus of constant width in radius R=sqrt X. This yields error O(R) and does not resolve [the Hardy scale O(R^(1/2+epsilon))](https://arxiv.org/abs/2305.03549).

For a constant displacement budget h on a finite balanced ledger, the [Hall–Strassen condition](https://www.sciencedirect.com/science/article/pii/S0167715224000580) can be phrased as a family of interval cuts: every interval's supply must fit in the demand of its h-enlargement. Indeed any subset of suppliers has a neighborhood that splits into interval components. In each component filling the gaps between the first and last supplier does not enlarge its neighborhood, so any failed subset inequality is witnessed by an interval. With integral capacities this is ordinary matching after duplicating slots. This gives a Vitali-style reduction to ordered windows, but a cover that merely touches every point cannot prove the capacity inequalities. On variable scales this note uses the cumulative-rank argument instead of asserting an identical arbitrary-window reduction.

## 4. What tournaments add to this picture

A tournament can record the original **joint relation**: orient each comparison from a surplus port to a deficit port precisely when both its radial interval and its mark guard allow that pairing; orient it backward otherwise. Orders within each shore can be chosen independently. In the finite signed cover problem the relevant invariant is the weighted forward neighborhood of a set, not the two shore degrees separately or the total number of allowed arcs. This is a genuine way to use the pair-address staircase, but the resulting tournament is a representation of a matching instance, not a claim that its Hamiltonian path count equals a matching count.

The older [Vitali continuation atom](../pollock_vitali_four_window_atom_20261203/README.md) retained the addresses where holes of several windows overlap because their separate hole counts were insufficient. That is exactly the useful comparison here. The [infinite staircase Vitali relation](../micro_macro_descent_atlas_20261205/SECOND-DIFFERENCES-STAIRCASE-ERASURES-AND-VITALI-ORBITS.md) asks a different question about measurable transversals; rank coupling here does not choose representatives of finite-switch orbits. Also, on a finite two-shore network two transports with the same marginals differ by a circulation, decomposable into alternating even cycles by balancing the positive and negative differences. These are edits of the pairing, much like the previous [invisible six-cell trade](../gauss_disk_two_metagraphs_20261208/README.md), not certificates of the desired short range by themselves.

The prime-bank theorem is a positive scale separation: **a bounded named horizontal box can survive exact signed cancellation at the ordinary Gauss scale**; preserving the entire natural shell box at conjectural scale is arithmetically impossible in this model. A proof improvement has to exploit signed cancellation between different large prime rosters while retaining a bounded or softer common continuation. The rank/Hall theorem tells us exactly what estimate remains, not that selection itself creates it.

Replay: node verify.cjs.
