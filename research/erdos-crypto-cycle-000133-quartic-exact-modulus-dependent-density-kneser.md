# 000133 — close the quartic density gap: exact modulus-dependent Kneser threshold

Cycle 200/223. Independent combinatorics. The 5/9 prime-quartic sufficient density from 132 was not sharp. A graph sumset argument with Kneser's theorem closes it and all composite cyclic moduli at once.

Let A⊂Z/n and M the integer incidence matrix of four-element multisets from A with target s. Define q₀ as the smallest odd prime divisor of n, if it exists; otherwise q₀=∞. Then the **sharp universal sufficient density** is
|A|/n > (q₀+1)/(2q₀)
(interpreted as >1/2 for powers of two).
Above it, coker M ≅ Z/g × Z/(4n/g), g=gcd(4,n,s), for any target. Exactly at the threshold there are zero-target counterexamples. For odd prime p this is |A|≥(p+3)/2, closing the gap from 132; for n with smallest odd divisor 3 it is the earlier 2/3. For n=2^a it is 1/2. This is the precise prime-versus-composite refinement.

## A Freiman graph with no vertical ambiguity
Let H be the universal cokernel and B={(a,e_a):a∈A}⊂(Z/n)×H. Since |A|>n/2, A+A=Z/n. Any two equal-sum pairs can be completed by a shared pair of allowed fillers to four entries with sum s. Hence the projection B+B→Z/n is a bijection: every first coordinate has exactly one second value.

Use [Kneser's addition theorem, DeVos proof](https://www.sfu.ca/~mdevos/notes/misc/kneser.pdf): for finite nonempty B in any abelian group, with sumset stabilizer K, |B+B|≥2|B+K|−|K|, and the quotient by K has aperiodic double. Projection K→Z/n is injective because a nonzero vertical period would violate the unique value for each first coordinate of B+B. Thus K has size l dividing n and is the graph of a homomorphism over a cyclic subgroup L. Let q=n/l.

In the quotient by K, write B' for the image. Its double has exactly q elements, one over each element of (Z/n)/L, because the original double consists of whole K-cosets with bijective projection. B' itself projects injectively: adding a fixed b'_0 to any purported equal-coordinate pair would violate uniqueness in the double. Kneser in the aperiodic quotient now gives q≥2|B'|−1. Also |A|=|B|≤l|B'|. If q even and q>1, this implies density≤1/2, contradiction. If q odd≥3, q≥q₀ and density≤(q+1)/(2q)≤(q₀+1)/(2q₀), again contradiction at the stated strict threshold. Therefore q=1 and B+B is a coset of a full graph subgroup K; fixing any b∈B shows B lies in a coset of K. The residue mark e_a is hence affine in a in the universal quotient H. The exact relation presentation follows as in 129, with the onto reverse map showing no further collapse.

## Sharpness
If q₀ odd finite, allow exactly the preimage of the interval {0,…,(q₀−1)/2} in the quotient Z/q₀. Its density is (q₀+1)/(2q₀). At target q₀−1 in that quotient, integer four-tuples have only one possible sum in [0,2q₀−2], namely q₀−1. Mapping e_a to 4·(chosen representative of its quotient residue)−(q₀−1) gives a nonzero homomorphism to Z killing every column. The cokernel has free rank. Translate A in the quotient by a constant c with 4c≡−(q₀−1) to make the target zero; pull back to the cyclic group. For powers of two, the even subgroup at density1/2 has half-size torsion (full incidence in Z/(n/2)), not the expected 4n order, as in 130. Both are sharp actual countermodels in the residue-multiset setting.

## Fresh roots
* [Freiman pockets and the 2n−1 recursion](../07-reflections/lrc-pockets-are-freiman-dimension-and-the-2n-minus-1-recursion-kps.md): an aperiodic graph double has the exact 2|B|−1 lower price; quotient periods must be accounted for physically.
* [Antipodal divisor graph quotient expansion](./erdos-straus-antipodal-divisor-graph-quotient-expansion.md): stabilizer quotient changes apparent density without erasing named fibres.
* [Conductor support arithmetic audit](../05-knowledge/results/norm7_taxonomy_zero_20261026/arithmetic/CONDUCTOR_SUPPORT.md): separating prime support is an actual invariant, here the *smallest odd divisor* controls the sharp threshold.
* Shannon and Hardy's prime/composite Kummer registers provided a natural inspiration for taking the true conductor of the obstruction. This theorem is exact for cyclic-group multiset incidence, not an assertion that actual four-factor prime tuples are dense or that Andrica follows.
