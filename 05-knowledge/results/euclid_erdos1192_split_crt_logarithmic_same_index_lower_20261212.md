# A logarithmic same-index tax for split cubic CRT menus

For the pure-Fourier split-prime weighted cubic moment map used in [Hadamard's smooth menu](https://github.com/eliottcassidy2000/math/blob/98c0af161d11ff67038e6d7eef27c30691e2f7c5/05-knowledge/results/hadamard_erdos1192_split_cubic_smooth_prime_power_menu_20261212.md), **every** collection of at most
$$
L_p=\left\lfloor\frac{\frac12\log p-\log\log p-C_0}{\log4}\right\rfloor
$$
additive translates misses some target mod p, for an absolute constant and sufficiently large split primes. The shifts may move all three moment coordinates; even singular preimages cannot repair this miss.

Consequently, let P be a bank of split primes, and let rho_p be the smooth-image density. Any one menu whose **same index** supplies a smooth chart at every prime obeys, for each R contained in P,
$$
 M\geq \frac{1+\sum_{p\in R}L_p}{\prod_{p\in P\setminus R}\rho_p}.
$$
Take L_p=0 below the large-prime threshold. In particular the volume lower bound is multiplied by at least a constant times log(max P), by reserving the largest prime. The result also holds for mod-p coverage without smoothness if rho_p is replaced by the ordinary image density. The greedy upper bound is of order log(product P) times the volume bound, so for any fixed number of large split primes this closes the order of growth (with smooth and ordinary densities separately).

## Arbitrary shifts separate on a generic slice

[Kaczynski's concurrent arbitrary-placement result](https://github.com/eliottcassidy2000/math/blob/dddee1850a44e2ddb66e1aa46d414fe6e83fd301/05-knowledge/results/kaczynski_split_cubic_arbitrary_menu_lower_and_two_slot_pell_20261212.md) gives the same leading local threshold. The additive-width refinement and simultaneous-bank amplification are the claims here.

Use original additive output coordinates (s,t,C), with C equal to three times the third moment. For a translate (a,b,d) the source Fourier coordinates on the target (s,t) slice are
$$
S=s-a,\quad r=(3(t-b)-S^2)/2,\quad K=Sr^2(S^2+r)^2.
$$
Away from K=0, the full source fiber is given by C-d=w+K/w² with w nonzero. This is a degree-three separable rational map; its three finite critical points are the distinct roots of w³=2K and have distinct critical values. Their branch polynomial is
$$
(C-d)^3-27K/4,
$$
and their inertia consists of transpositions. The cover is geometrically S3 by transitivity and a transposition.

In the rational function field over the algebraic closure of F_p in (s,t), each branch polynomial is irreducible: the valuation of K along s=a is one and hence K is not a cube. Distinct triples produce distinct monic polynomials. The C² coefficient detects d. Equality of K detects a from the unique vertical factor, then detects b from the sum of the two t-roots b±S²/3. It follows that the pairwise resultants are all nonzero polynomials of bounded degree, uniformly even for arbitrary shift choices mod p. For m distinct translates, at most O(m²p) lower pairs hit a zero K or one of these resultants. Thus a good F_p slice exists in the stated range.

On that slice the product geometric monodromy is S3^m: inertia at a finite branch point is a transposition in just one factor. Because the simultaneous group projects onto S3 on every factor, conjugating that element generates the entire coordinate factor. Arithmetic monodromy is then the same full product. No argument about common ramification at infinity is needed.

## Uniform all-miss count on a good slice

For S3 the derangement indicator is (1+sign-std)/3 and its dimension-weighted character norm is 4/3. On the punctured height line, all branch heights and infinity removed, expand the product of these indicators into characters of S3^m. Each nontrivial representation of dimension D gives a tame lisse sheaf of rank D, with no invariants, at most 3m+1 geometric punctures and compactly supported H^1 dimension O(mD) by Euler characteristic. The trace formula and [Deligne's weight bound](https://numdam.org/articles/10.1007/BF02684780/) give a total error O(m sqrt(p) (4/3)^m), with an absolute implied constant. The trivial term contributes (p-O(m))/3^m. The ratio of error to main term is O(m 4^m/sqrt(p)), less than one in the claimed range for sufficiently large C_0. Off the branch heights an F_p witness exists exactly when Frobenius fixes a sheet. Repeated shifts can only reduce the distinct count.

## The CRT averaging step

Fix a target outside R. Call a menu index live if it covers those outside coordinates, according to the selected smooth or ordinary rule. If at most sum L_p indices survive, partition them among the reserved primes into blocks of size at most L_p. At each reserved prime choose a target missing the assigned block. The combined CRT target misses every index. Thus each outside target has at least 1+sum L_p live indices. Averaging over outside targets counts each index with probability exactly product rho_p over outside primes, because the targets are uniform and independent and translates preserve size. This proves the bound. The single-prime proof supplies a stronger local assertion than vertical-only menu independence; arbitrary lower moves are accounted for by the irreducible branch polynomials.

This lifts the earlier density-only bound, not a claim about bounded-height global witnesses or positive-integer Collatz.
