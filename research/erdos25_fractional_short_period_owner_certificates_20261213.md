# Erdős #25: fractional owner certificates read the same period-escape residual

Start from the [canonical first-address residual and its relative-period test](https://github.com/eliottcassidy2000/math/commit/616e9d7d0efeedd223ca5ada956fb0d07d798598) and the [fractional activated envelopes](https://github.com/eliottcassidy2000/math/commit/352b153ec640521b600ec0b1a4aaa5529085341b). This adds overlapping modular certificates to the **logarithmic-only** residual test. It is not a proof that the residual is null for general [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

Order rules by activation (or by increasing modulus in the original problem). For every owner row take its **exact** profinite first-owner set, namely the current cylinder minus all earlier cylinders. Assign countably many weighted cylinders L, each contained in its named exact owner set. Weights w_L≥0 cover each point of each owner set with total weight at least 1. Put P_L equal to the cylinder period and assume sum_L w_L/P_L<∞. Activation of a certificate is its **owner's** activation, not its own period.

For C≥1 and an activated hit n let
```
F_C(n) = sum { w_L : n belongs to L, P_L ≤ C n }.
```
Only its named owner contributes, since the exact owner sets are disjoint. For any 0<δ<1, the set {n an activated hit: F_C(n)<δ} differs from the canonical startup residual by a set of **natural density zero**. Thus exactly this fractional, possibly overlapping period test also works for logarithmic density and on every fixed residue chart.

## Proof

Take one exact disjoint guard partition defining the startup set S and repeat set R. As in the canonical proof, R has natural density equal to full Haar mass α, and the union of any fixed prefix of owner rows has the corresponding smaller Haar mass.

*On the repeats.* Fix a finite owner prefix. At each point, some finite list of its covering certificates already gives weight strictly larger than δ. The superlevel set of any such finite list is clopen. Compactness of the finitely many exact owner sets gives one finite list with coverage larger than δ everywhere on the prefix. Once n exceeds all of their periods, they are all counted in F_C. Thus R intersected with the low-score set is, up to finitely many points, outside any given finite owner prefix. Its upper natural density is bounded by α minus that prefix’s Haar mass: the prefix belongs to R except for finitely many selected startup points. Let the prefix increase.

*On the startups.* On S, any fixed finite list of certificates contributes at only finitely many points, because each certificate has a fixed owner row, which has finitely many startup points in the chosen disjoint guard. On the remainder of S through X, if F_C≥δ it must be supplied by the remaining certificates of period at most CX. A progression of period P_L≤CX meets [1,X] in at most X/P_L+1≤(1+C)X/P_L points. Summing with weights and dividing by δX bounds upper normalized count by (1+C)/δ times the tail sum of w_L/P_L. This goes to zero. These two statements give the claimed symmetric difference. All weighting is of actual named period witnesses; a certificate extending outside its owner does not qualify.

## Why forcing short certificates to be disjoint can be expensive

Fix an integer K≥1 and any number h≥2 of marks. Choose distinct primes p_1,…,p_h>K with sum 1/p_i≤1, and let F in the quotient variable k be the union of k≡0 mod p_i. These h overlapping leaves of period p_i are an exact weight-one cover; their total price is at most 2 μ(F) since 1−prod(1−1/p_i)≥1−exp(−sum 1/p_i).

Take L=lcm(1,…,K). Choose positive k_i by CRT with k_i≡0 mod p_i, k_i≡1 mod p_j for every j≠i, and all k_i≡0 mod L. Any congruence leaf wholly inside F is itself contained in at least one of those prime leaves: if not, each prime dividing the period fixes a nonzero residue, while at each remaining prime one can impose a nonzero residue by CRT. Hence any valid leaf through k_i must have period divisible by p_i, and the shortest period is exactly p_i. If such a leaf has period at most K p_i it is p_i t_i with t_i≤K. For distinct marks i,j the gcd of two such periods is gcd(t_i,t_j), which divides L and hence k_i−k_j. The leaves therefore intersect. In **every disjoint exact guard**, all but at most one of the marked points must use period larger than K times its shortest pointwise period.

This is an actual finite first-owner quotient row. Put D=prod p_i. For each forbidden residue b mod D choose a different fresh prime r_b>D, and let m=prod_b r_b. Take the late rule n≡0 mod m. The earlier modulus D r_b, with residue m b mod D r_b, forbids exactly k≡b mod D on writing n=mk, because m/r_b is coprime to D. All earlier moduli are below m and distinct; choose primes p_i≥3 so there are at least two forbidden residues. The owner quotient set is exactly F. This supplies arbitrarily large finite period distortion even as the overlap cover pays less than twice Haar. It is not a construction of a positive-density startup residual.

The old [rational-jump CRT dichotomy](https://github.com/eliottcassidy2000/math/blob/513476517759604b92c55e085b2b98a50a6466cb/01-canon/theorems/THM-2520-rational-jump-crt-dichotomy-and-delayed-owner-forcing.md) suggests keeping the prime layers as named witnesses rather than forcing an artificial common clock. The open step remains to build sufficiently cheap short-period covers on arbitrary late owners, or independently control the actual fractional-low-score set.
