# The full eleven-prime gap wheel has a linear constructive cutoff

Let d→infinity through multiples of 2310 and X=10d. There is a shared admissible CRT class for eleven marks n+jd, 0≤j≤10, in which every other offset 0<h<X is hit by a prime at most **O(d)**. This holds for every d in the stated range, not only smooth d. In fact if the smallest prime not dividing d tends to infinity, the cutoff can be taken
```
B ≤ (1 + exp(−EulerGamma) + o(1)) X
```
in the sense of a limsup bound on the least admissible cutoff. The conclusion is only wheel compositeness: for sufficiently large representatives the intended marks avoid the bank and the other terms are composite, without any assertion that the marks themselves are prime.

## Carry the entire base survivor set

Set D=rad(d), ρ=φ(D)/D, and E=2^ω(D). Fix any unit class n mod D; this makes all marks admissible at primes dividing d. The full base survivor set is {h: gcd(n+h,D)=1, 0≤h<X}, minus the ten half-open marks. It has Xρ−10 points because D divides X. In particular it is **not** just the offsets divisible by D; compare the [finite full-wheel survivor bracket](https://github.com/eliottcassidy2000/math/commit/eb10945c7957d929176ec20f933f245088813b06).

Consider a prime p≤X with p not dividing d. The eleven forbidden hit residues jd mod p are distinct since p≥13. Each such residue meets the base survivor set in ≤ρ X/p+O(E) offsets: write n+h=pz+c in that residue, obtaining one exclusion modulo each prime dividing D, and apply exact inclusion-exclusion over the divisors of D. Its main density is ρ, with at most E total rounding error. The same bound would follow by translating the progression index so that the divisibility exclusions are the zero residues modulo D.

Greedily choose the allowed hit residue containing most of the remaining offsets. If U were the prior survivor count, the forbidden residues hold at most 11(ρ X/p+O(E)) survivors, so a valid upper recurrence is
```
U_next ≤ (1−1/p)U + O(ρ X/p² + E/p).
```
Here division by p rather than by the number of allowed classes gives a weaker bound that remains valid even if the displayed lower estimate for the removal is negative.

## Cancellation of the mandatory-prime density

Let P(z) be the product of (1−1/p) for primes p≤z not dividing d. It is at least the full prime product, in particular ≫1/log(2z) by [Mertens' product theorem](https://www.scilit.com/publications/258647ac9c5f9f54d3bb19ff61fae1de). Divide the recurrence by P(p) and sum:
```
U(X) ≤ P(X) [ Xρ + O(ρ X Σ_active log(2p)/p² + E log² X) ].
```
Since E=X^{o(1)} uniformly (for every fixed η>0, split the distinct prime factors at 2^(1/η) to get E≤C_η X^η), and ρ≥1/E, the last error is o(ρX). All mandatory primes are ≤d≤X, so P(X)ρ equals the **full** product of (1−1/p) through X, exactly. Thus U(X)=O(X/log X) uniformly, even when the divisor set changes with d. If the first active prime tends to infinity, the convergent active error sum tends to zero, giving U(X)≤(exp(−EulerGamma)+o(1))X/log X.

The prime number theorem supplies enough fresh singleton primes in (X,AX] for a fixed A. Each has p>X, so it can be assigned to hit any one remaining non-mark without hitting any of the eleven marks (all positions are distinct modulo p). These assignments combine by CRT with the base and greedy choices. In the least-active-prime regime take A=1+exp(−EulerGamma)+ε for any fixed ε>0, proving the sharper limsup. For any additional wheel prime through B not already assigned, choose an arbitrary admissible class; it can only remove survivors. The proof gives no matching lower bound on the optimal B.

## Archive draws

- [Singular-series product versus covering](https://github.com/eliottcassidy2000/math/commit/fc3f3ae32ab186df8e218a1b3e83f0627efd6396): multiply the main density factors before estimating the sieve budget.
- [Coprime interval charts](https://github.com/eliottcassidy2000/math/commit/83db1bdac3f414d5e2ee2f1ddacc7ed523438c11): apply the interval bound in the progression index, without deleting unmarked integer offsets.
- [Greedy cover obstruction](https://github.com/eliottcassidy2000/math/commit/b5d5882439a3dbae84f38c1771bf56b8edce2b53): use greedy coverage only for the linear bank bound, not as an optimality claim.
