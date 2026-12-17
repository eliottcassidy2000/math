# Pooling the twin roots changes the sharp private-prime cutoff from quadratic to cubic

The [named-root quadratic gate](https://github.com/eliottcassidy2000/math/blob/f67ade13c78dd0a7d1be78a21954a4131e32f48b/research/heraclitus-twin-named-root-private-live-prime-exact-cofactor-gate.md) controls a single residue class. The [pooled read-two bound](https://github.com/eliottcassidy2000/math/blob/4aae7694f41c0eb2ada2bb63958e86ca7f53640b/research/twin-chowla-read-two-concentration-without-rough-row-cap.md) instead uses at most two reads per prime *per root*. Here is the precise obstruction to global privacy in one modulus, even if all roots are pooled.

Take distinct odd starts in (X,2X] with q|n(n+2), where q is odd. Suppose the same prime p not dividing q occurs in two rows. Encode its two occurrences as a p and b p, with sign e=+1 if ap is the first endpoint of its row and e=−1 if it is the second (the other endpoint is ap+2e). Define f the same way for bp. Set g=gcd(a,b), and H=|fa−eb|. Distinctness makes H>0. For each odd prime power l^k || q, simultaneous retention requires exactly one of these local cases:

* If l divides both cofactors, k ≤ min(v_l(a),v_l(b)); p is unconstrained locally beyond being a unit.
* If l divides one cofactor, say a, then k ≤ v_l(a), and p ≡ −2f/b mod l^k.
* If l divides neither, then l^k | H and p ≡ −2e/a mod l^k.

This follows immediately from q | a(ap+2e) and q | b(bp+2f). In particular these cases are sufficient for the existence of a compatible unit class of p modulo q by CRT; for fixed cofactors and compatible signs, Dirichlet supplies infinitely many primes in a chosen compatible unit class. Octave membership must still be checked separately.

The three cases respectively assign the entire prime power to g, (a/g)(b/g), or H/(2g). Thus
```
q | a b H / (2g²).
```
If p>Y and T=(2X+2)/Y, both a,b<T and H≤a+b<2T. Therefore q≥T³ forces *every* prime p>Y coprime to q to be private across all roots in the entire octave. This proof needs no square-root cutoff and no cap on the number of live coordinates per row. Freeze primes ≤Y and primes dividing q in the random completely multiplicative sign model. Every retained row with at least one odd-exponent live coordinate is a fair sign, and the live coordinate sets of distinct retained rows are disjoint. The signs are exactly independent even after pooling. Arbitrary deterministic gates and weights preserve it. For q comparable to X^(37/38), the sufficient exponent is Y=X^α with α>77/114. This does not ensure that any particular balanced frontier board contains live rows.

## Sharp constant and an all-four-gates witness

Choose a≥5 odd, b=a+4, c=a+2, q=abc. These three factors are pairwise coprime. For opposite shores (e=+1,f=−1), impose
```
bp ≡ 2 mod a,    ap ≡ −2 mod b,    ap ≡ −2 mod c.
```
The last congruence also gives bp≡2 mod c since b≡−a mod c. Take a prime p in this unit class arbitrarily large compared with b², X=(bp−1)/2 and Y=p−1. Both starts ap,bp−2 are in the octave and each reads p. T/b tends to 1 and q/b³ tends to 1, so q/T³ tends to 1 from below. The cubic constant cannot be lowered uniformly. The two rows must have different roots for large a by the named-root gate, since q>T². In this family Y>sqrt(2X+2), and q>T² also rules out a second live prime in either row, so their read is literally the same one random bit up to frozen signs.

Squarefree q can be imposed in this family: count odd a for which a,a+2,a+4 are each squarefree. For every odd prime l, at most three classes mod l² are excluded. The small-prime CRT density has a positive limit, and the large-square tail after cutoff Z is O(A/Z+sqrt(A)) among a≤A, by summing A/l²+1 for each of the three forms. Pairwise coprimality now makes abc squarefree. This argument does not impose squarefree quotient gates universally.

Concrete witness with both properties: q=3315, p=11161, X=94868, Y=11160. Starts 145093 and 189735 have residues 2548 and 780 and named factor pairs (13,255) and (195,17). Their quotients are (11161,569) and (973,11161), all squarefree. The exchanged live coordinate therefore survives the four gates. Verified the divisibility envelope on 14,430 actual modular coincidences for odd cofactors below 30 and moduli at most 101, including both orientations. No deterministic cancellation or unproved prime-pair assertion is used here.
