# From the four-phase wheel to bounds on consecutive-prime runs

Let a run start at an odd prime A and have consecutive prime gaps equal to twice the periodic half-gap list (g,g+d,g,g−d), with g>d>0. Let n be its number of vertices; truncate to n'=4 floor(n/4) when applying the finite formula. The phase is named: its first gap is 2g.

## Unconditional transfer and the RH version

For n'=4m≥56, every odd prime p≤(4m−1)/3 divides g. There is no small-start exception. To see this first use the lane A+8jg, 0≤j<m. If p≤m/2 and p∤g, at least two of its distinct entries are divisible by p, impossible for a prime list. The product of the odd primes ≤m/2 therefore divides g. It is >2m: for the largest such prime q≥7 the odd primorial through q exceeds 8q (start with q=7 and use Bertrand to induct), while the next prime is <2q and m/2 is below that prime. Now Bertrand plus consecutivity at the very first gap gives A>2g>4m. Thus none of the primes in the full wheel can equal a selected entry. If p∤g, the first two lanes normalize to length-m cyclic intervals shifted by 4^{-1} mod p. The circular separation of their starts is (p±1)/4, so the two intervals cover the circle when m≥(3p+1)/4. That contradicts the absence of multiples of p, proving the claim.

In particular log g≥(1/3−o(1))n, uniformly in d. Let F(A) be any upper bound for the next prime gap at A. Since 2g≤F(A), this gives n≤(3+o(1))log F(A) along growing runs. Consequences:
- Baker–Harman–Pintz (https://doi.org/10.1112/plms/83.3.532): n≤(63/40+o(1)) log A unconditionally.
- RH and Dudek–Grenié–Molteni (https://arxiv.org/abs/1503.05403): n≤(3/2+o(1)) log A.
- A Cramér-type O(log² A) bound would give n≤(6+o(1)) log log A.

Here an interval theorem stated at the right endpoint gives the same exponent at A, by applying it at A+C A^theta (or A+C sqrt(A) log A). These are bounds in the *starting prime*, not merely scan ceilings. Runs beating the RH coefficient by a fixed positive amount along an unbounded sequence would disprove RH. The implication is one way: no such runs does not control all prime gaps. Likewise, a one-start wheel lower bound for a tower only transfers where actual data impose that wheel constraint, not to independently translated samples.

## What the reverse direction takes

For fixed d coprime to 15 and g constrained by 15|g, the [sharp wheel theorem](https://github.com/eliottcassidy2000/math/blob/6c1d7b95eb80ddc9643c0801b48f8bdd93a93906/research/gilbreath-four-phase-sharp-primorial-exponent-one-third.md) gives least admissible log g=(1/3+o(1))n. Under Dickson it is also sharp for genuine consecutive-prime length at a center budget G, with no cutoff on A: (3+o(1))log G. To force consecutivity, for every omitted offset choose a different prime greater than the span and impose that it divides that missing entry. No wanted offset dies at those primes. The remaining affine forms are admissible; Dickson gives infinitely many translates at which the assigned divisors are proper. See [Granville, Prime Number Patterns](https://dms.umontreal.ca/~andrew/PDF/PrimePattMonthly.1.pdf). Thus a uniform improvement below the coefficient 3 at a center budget would contradict Dickson; an improvement in the A-budget is a different question.

## Same origin versus common residues

Two truly consecutive lists with the same first prime must agree through the end of the shorter. Two amplitudes with the same g and at least three vertices agree through the first jump and disagree at the next. Their common wheel start is therefore only a residue witness for a union of prime offsets; it cannot realize both as consecutive from one integer. The obstruction predates RH, Dickson, or estimates of the center.

For finite disjoint windows a common residue modulo M instead has an exact conditional test. For each p|M, all the offset sets must have a common allowed starting residue. At every unmarked prime each offset set need only be individually admissible. Necessity holds when the starts exceed the marking primes. For sufficiency under Dickson, choose translations T_i congruent to 0 mod M and arrange, at the other primes up to the total number of desired offsets, that each T_i moves a local allowed starting residue to the common reference residue 0 (T_i equals that allowed residue mod p). CRT lets the translated windows be disjoint. Larger unmarked primes cannot be covered by the union. Add the omitted-position CRT marks to this one union and apply Dickson.

There is a small actual witness, independent of Dickson. At g=6 and amplitudes 1 and 4, the five-prime segments starting 670991 and 122219 are consecutive and their starts agree modulo 42. They cannot have starts agreeing modulo 5 (above prime 5): the allowed residues are respectively {1} and {4}. Lists: (670991,671003,671017,671029,671039) and (122219,122231,122251,122263,122267). The corresponding offsets are (0,12,26,38,48) and (0,12,32,44,48). A direct Eratosthenes sieve to 3,000,000 verifies both examples. This modular mismatch is distinct from the same-origin prefix obstruction; it persists even when the windows can be translated apart.

## Limit of transfer to Gilbreath

The repeated patterns above have constant second differences in the absolute-difference table of half-gaps. Excluding very long exact repetitions does not control a general difference cone or the marked wall anchored at prime 2. The only bridge justified here is: a prime-gap theorem caps the size of the period center, hence caps the number of repetitions. To prove Gilbreath using it one would need an independent argument turning a first wall failure into a run beyond that bound.
