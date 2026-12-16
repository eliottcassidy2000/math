# Prime runs: an upper-bound sieve for prescribed folded rows

This is a counting result for **actual consecutive primes**, complementary to the [four-phase minimum-center wheel](https://github.com/eliottcassidy2000/math/blob/6c1d7b95eb80ddc9643c0801b48f8bdd93a93906/research/gilbreath-four-phase-sharp-primorial-exponent-one-third.md) and its [pointwise transfer](https://github.com/eliottcassidy2000/math/blob/56a71acff1c51dd2c08a3c004b1d6a0df4d7cd8f/research/gilbreath-wheel-transfer-actual-prime-runs-and-converse.md). It uses the [sparse exception charging](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/sparse-exception-charging) dictionary: charge long spans globally, and use local algebra to count the short ones. The sieve and affine-family average are the same inputs as in [Chojecki's Erdős #852 paper, Lemmas 2–3](https://www.ulam.ai/research/erdos852.pdf); the algebra below supplies a different, folded-row family.

## Folded-row upper bound without a periodicity assumption

Let D list absolute neighboring differences. Fix k≥2, a depth j from 0 through k−2, and an entire prescribed integer row w of length k−1−j. The number of starting primes in [X,2X] for which the k-prime consecutive window has half-gap vector u satisfying D^j u=w is

    O_(k,j,w)( X / (log X)^(k/(j+1)) ).

More generally, allow w itself to vary in a fixed affine integer family with s parameters, each parameter O(H) when the window span is at most H. The bound becomes O(X/(log X)^(k/(j+s+1))), which gives a density saving among primes if k>j+s+1.

**Proof.** Write P_i for the ordered primes. Every elementary gap occurs in at most k−1 of these windows, and for fixed k the last endpoint is ≤3X for all sufficiently large X. Thus the sum of window spans is O_k(X); spans >H account for O_k(X/H) starts. For spans ≤H, choose a sign for every comparison and record the leftmost entry of each of the j rows of depths 0,...,j−1. Every recorded value is in [0,H]. The inverse recurrence row[i+1]=row[i]±next_row[i] shows that every gap, then every offset from the starting prime, is affine in these j entries and the s row parameters. There are only finitely many sign banks for fixed k, and actual offsets are distinct. The affine-family singular-series average is O(H^(j+s)), and the upper-bound sieve counts the associated prime starts by O(X H^(j+s)/(log X)^k), plus O(H^(j+s)) if using the version with an additive constant. With H=(log X)^(k/(j+s+1)), the additive term is negligible and the stated bound follows. Discarding nonpositive gaps or repetitions can only decrease the count.

For example, fixing the value d of every first folded gap bounds a k-prime run by O_(k,d)(X/(log X)^(k/2)) without assuming any repeating signs. Allowing d to vary costs a third denominator rather than a second: O_k(X/(log X)^(k/3)). An all-zero second fold is the varying-d first-fold problem verbatim, so it inherits k/3 rather than being treated as an unrelated row condition. More generally the zero row at depth j≥1 is equivalent to a constant row at depth j−1, and either description gives denominator j+1. This is a scarcity theorem, not exclusion of every such window and not a proof of Gilbreath's leading-one condition.

## Combine the wheel with span charging, instead of choosing between them

Fix d>0 and the four-phase half-gaps g,g+d,g,g−d, with g>d. Let N_n(X) count n-prime consecutive windows of this type starting in [X,2X], and take n at least k for fixed k≥2. Set m=floor(n/4) and Q_n equal to the product of odd primes through (4m−1)/3, with empty product 1. The established O(log X) pointwise length cap allows us to take n=O(log X); for larger n the count is zero. In particular each relevant window fits in [X,3X], and all primes in the window exceed the wheel primes used here.

Then uniformly in n,

    N_n(X) ≪_(k,d) X · min( 1/Q_n,
          (log log X)^((k−1)/2) / (sqrt(Q_n) (log X)^(k/2)) ).

The constant does not depend on n. To see the divisibility directly, in the first 4m vertices, the two lanes of offsets 8gj and 8gj+2g each have m sites. If p does not divide g, dividing by 8g gives two circular intervals separated by 4⁻¹. Its smaller chord has length (p±1)/4, and for p≤(4m−1)/3 the longer chord is at most m, so these two intervals fill the wheel. Hence all these primes divide g. If g≥H, every gap of the run has size ≫_d H for H≥2d+2 (or use g−d≥g/(d+1) for integer g>d). Telescoping spans and charging each elementary gap to at most n−1 windows gives O_d(X/H), uniformly in n. In particular g≥Q_n gives O_d(X/Q_n).

For Q_n≤H and centers g≤H, keep only the first k primes. There are at most H/Q_n integral centers. The singular series of distinct offsets of size O_(k,d)(H) is O_(k,d)((log log(3H+3))^(k−1)): at collision primes its local factor is at most (1−1/p)^(1−k), and at noncollision primes it is at most one. The collision primes divide the nonzero product of pairwise differences, of size O_(k,d)(H^(k(k−1)/2)); Mertens' estimate gives the claimed bound by separating primes at log(3H+3). Thus the short-center contribution is O(X H (log log X)^(k−1)/(Q_n (log X)^k)) for H≤X. Optimize with H=√Q_n (log X)^(k/2)/(log log X)^((k−1)/2) when Q_n≤(log X)^k/(log log X)^(k−1); this choice is only polylogarithmic. Otherwise the 1/Q_n bound is stronger. The branch change is quantitative: when Q_n=(log X)^(k/2), for example, the combined exponent is 3k/4 rather than k/2, apart from log-log factors.

Since log Q_n=(1/3+o(1))n, for each fixed ε>0 all but a vanishing fraction of prime starts have no four-phase window of length ≥(3+ε)log log X even with the bare span estimate. For a specified amplitude d, the hybrid bound (or fixed-depth bound) gives more: for every M, choosing a large fixed k makes the number of such length-n starts O(X/(log X)^M) uniformly for n≥k. Neither claim is a pointwise log-log bound. A one-exception obstruction or control of the largest gap would still have to come from elsewhere.

## Finite sanity check

Sieve all integers through 40,000,000, take consecutive windows entirely in that range, and scan each odd starting prime. For the named four-phase orientation with any d>0, the histogram of maximal prefix lengths ≥5 is 3028,254,17,4,2 at lengths 5 through 9. The length-nine starts are 362333 with (g,d)=(3,1) and 19786211 with (6,3). In the less constrained constant first-fold problem the maximum is ten, attained, for example, at 55793 with (g,d)=(3,1). To reproduce the four-phase scan, test d=u[1]−u[0]>0, u[2]=u[0], u[3]=u[0]−d, then extend while u[i] equals the phase at i mod 4. For the folded scan extend while |u[i+1]−u[i]| is unchanged (including zero). The data are only a finite check, not an input to either proof.
