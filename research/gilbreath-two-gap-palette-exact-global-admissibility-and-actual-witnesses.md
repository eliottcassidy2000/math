# The two-gap palette has an exact global prime-tuple cutoff

[Euler’s inverse-residue cutoff](https://github.com/eliottcassidy2000/abstract-structures/blob/d02d57483c4847ea170f787bd664b30176f7fdff/abstract-concepts/gilbreath-two-gap-palette-modular-pascal-cutoff.md) uses the smallest prime q not dividing an odd multiple of three b. Testing the remaining primes does not require a search over paths: each extra prime either kills **every** still-eligible cold position at a given length, or kills none. This gives the exact full admissibility cutoff, and the caps for b=9 and b=15 have actual consecutive-prime witnesses.

For each prime p not dividing 2b, let t_p=b^(-1) mod p in {1,…,p−1}, and set
```
U_p = p−2 if t_p=1, and U_p = 2p−1−t_p otherwise.
U   = min_(p∤2b) U_p.
```
It suffices to test primes p≤U_q+1. A palette word of n≥1 half-gaps is admissible as a prime tuple **iff** it has at most one cold gap 1, each hot run of b's has length at most q−2, and n≤U. The greatest admissible length is exactly U. By the usual independent interior CRT guards, conditional on Dickson every such admissible word occurs infinitely often as consecutive primes. The unconditional upper bound applies to primes above the finite test cutoff; a violating prime may otherwise be the small modulus itself.

## One-prime test, independent of cold position

The primes dividing b impose no further obstruction after the single-cold restriction: offsets occupy at most two residues at each odd such prime. Conversely two cold steps force all three residues modulo 3. Four or more hot steps are not ruled out in general, but q−1 hot steps would cover q, so both hot runs have length at most q−2.

For a one-cold word with cold at j (0-based), the prefix-point addresses after scaling by (2b)^(-1) modulo a prime p≥q are
```
[0,j] ∪ [j+t_p, n−1+t_p]  modulo p.
```
Both intervals have fewer than p points by the hot-run bound. If t_p=1 the first and second are contiguous and cover all residues exactly when n≥p−1. If t_p≥2 and the second starts at or before p, the address immediately preceding its start lies strictly above j, below p, and is absent from the second interval because that interval has fewer than p points. Thus there is a missing residue. If instead the second starts after p, its reduced start is at most j−1 and the union covers the circle just when its lifted end reaches 2p−1, i.e. n+t_p≥2p. This last inequality itself forces the start after p by the strict length bound. The coverage condition is therefore independent of j: precisely n>U_p. For an all-hot word the only constraint is n≤q−2. As U_q≤2q−3 and U_p≥p−2, all primes above U_q+1 are automatic. At length U a cold position exists whenever needed: allowable positions range from max(0,U−q+1) through min(U−1,q−2). This proves the full criterion.

For the conditional consecutive assertion, choose different guard primes beyond the whole span for the omitted interior integer offsets, disjoint from the small moduli, and impose the corresponding start congruences. No guard divides a selected form because its offset differs by less than the guard. At remaining primes the proved tuple admissibility is unchanged. This is the same named-guard transfer as in the [earlier wheel witness](https://github.com/eliottcassidy2000/math/blob/bf68f4885e354be17b159ff9c8b1626c0e4d8b27/research/gilbreath-prime-excursions-exact-caps-four-six-and-alternating-wheel.md); no prime-pattern conjecture is invoked for the concrete examples below.

## New exclusions and unconditional sharp examples

* **b=57**: q=5 has t=3 and predicts length 6 locally. But p=7 has t=1, so the true admissible cap is 5. All maximal addresses j=1,2,3 give zero apex.
* **b=183**: q=5 has t=2 and predicts 7 locally; p=7 has t=1 and cuts it to 5. Again every maximal address gives zero. Thus checking only the first missing prime can lose two full steps.
* **b=9**: the cap 5 is attained by the actual consecutive primes 8508473, 8508491, 8508509, 8508527, 8508529, 8508547, with half-gaps 9,9,9,1,9 and apex 0.
* **b=15**: the cap 5 is attained with **both** possible apices. The consecutive primes 12057887, 12057917, 12057919, 12057949, 12057979, 12058009 give half-gaps 15,1,15,15,15 and apex 0. The consecutive primes 78364547, 78364549, 78364579, 78364609, 78364639, 78364669 give 1,15,15,15,15 and apex **14 in the half-gap array**, or **28 in the full-gap array**. Both values use the same conventions throughout: the Pascal submask reads a difference of b−1 on the half-gap alphabet.

These finite certificates can be checked by exact trial division of all integers in the listed spans; no ergodic input is required. The [prime one-three apex transition](https://github.com/eliottcassidy2000/math/blob/8081be5f6ef548490d9708f644fde704e98138b1/research/gilbreath-prime-one-three-palette-forced-apex-and-sharp-length.md) was the case q=5, b=3; the [extremal cap-eight and cap-ten guards](https://github.com/eliottcassidy2000/math/blob/17cb4a524552eea2e088214e314dee9bbff74474/research/gilbreath-extremal-runs-self-guarded-at-both-ends.md) show a different situation where the omitted sites self-guard. The [K4,4 seam](https://github.com/eliottcassidy2000/math/blob/c0fb9b6ab1a9b2ee5537f3df58a34900c179d8f8/research/k44-rectangle-perimeter-lattice-seam-and-fault-distance.md) is a separate example where a further local obstruction acts on an entire class of candidate lifts, as p=7 does for b=57 and 183. This gives an exact palette theorem, not the leading Gilbreath wall.
