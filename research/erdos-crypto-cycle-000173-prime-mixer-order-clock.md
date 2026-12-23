# Cycle session 17/223 — 000173: exact prime-mixer threshold in two partition banks

Start 157, current 173, next 174. [Source overview](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000173-frege-depth-hierarchy) uses chains of matchings on tables, with a missing matching altering the information retained. Here we study a standalone, explicitly stochastic averaging analogue. No complexity-system separation or cryptographic protocol improvement is claimed.

Weil's current result prices full recovery by forest overlaps of two partition banks. The dual problem below prices TOTAL averaging, rather than recovery, and its exact obstruction is arithmetic, not a forest.

## Prime mixer theorem
Partition n=pk named coordinates into p blocks A_i of size k, and take the block mean in each A_i. Between this and a second p-block mean partition B_j (also of size k), apply r disjoint p-point averaging operations, each on a transversal of the A_i. Such averages are orthogonal projections over R. The triple product is the global mean J_n/n iff, writing h_j for the TOTAL number of mixer points in B_j, the unmixed intersections satisfy

|(B_j∩A_i) outside the mixer points| = (k−h_j)/p   for every i,j.              (1)

The reason is exact: after the first average every point in A_i has value a_i. Each transversal average becomes (Σ_i a_i)/p. The final average on B_j is [Σ_i c_ji a_i + h_j(Σ_i a_i)/p]/k, which equals (Σ_i a_i)/p for every input iff (1).

In particular h_j≡k mod p and 0≤h_j≤k, while Σ_j h_j=pr. Thus the minimum number of middle p-point mixers is exactly r_min=k mod p (least nonnegative residue). Necessity follows from h_j≥r_min for every j; sufficiency assigns exactly r_min points to each B_j and gives each unmarked intersection (k−r_min)/p points. This remains necessary even when each individual transversal is not a transversal of B. At the minimum, all B blocks read the same aggregate number r_min of marked seats, but their actual mixer colors may be arbitrarily unbalanced.

### Enumeration
For fixed first partition and fixed named disjoint transversals, the exact number of labeled second partitions giving the global mean is

Σ_{h} (pr)!/∏_j h_j! · [(k−r)! / ∏_j ((k−h_j)/p)!]^p,

where h_j∈{0,…,k}, h_j≡k mod p, Σ_j h_j=pr. The first multinomial distributes all distinct marked seats; the second distributes each of p independent unmarked A-blocks. This is bijective, not a sampling estimate. At minimum r=k mod p, with t=(k−r)/p, it simplifies to

(pr)!/(r!)^p · [(k−r)!/(t!)^p]^p.

If one additionally insists every original transversal also meet each B_j exactly once, replace the first factor by (p!)^r. The unconstrained optimizer has strictly more possibilities for r>1. Divide by p! for unlabeled second partitions.

Independent complete labeled-partition enumeration:
p,k,r : total second partitions / exact successes / individually balanced successes.
2,3,1 : 20 / 8 / 8.
3,2,1 : 90 / 0 / 0.
3,2,2 : 90 / 90 / 36.
3,4,1 : 34,650 / 1,296 / 1,296.
3,3,1 : 1,680 / 24 / 0.
3,3,3 : 1,680 / 1,680 / 216.
The balanced restriction really does lose solutions (e.g. 90 vs 36).

## Single unrestricted mixer and the order clock
If p is prime and p∤k, even allowing the sole p-point average to use several seats from the same first or second block gives no improvement. Let l_i,r_j count marked points in A_i,B_j. The equation becomes p*c_ji + r_j*l_i=k. Mod p every l_i,r_j must be nonzero. Their respective sums are p, so each equals 1. Therefore one mixer works iff k≡1 mod p, with precisely the transversal overlap structure above.

If k=q^a for distinct primes p,q, each block mean can itself be implemented by a q-ary Cartesian grid of elementary q-averages (a rounds, each averaging q along one coordinate). Thus one p-mixer between the two q-ary bank layers works exactly at a multiple of ord_p(q). The binary-to-ternary case has p=3, q=2: first positive rung a=2, total n=12, not n=6. At p=5, q=2, a=4 and n=80; at p=17, a=8 and n=4352. More generally for a prime Fermat number p=2^(2^s)+1, ord_p(2)=2^(s+1): the one-mixer clock has precisely that period. This is a real order obstruction, not a proof of the absence of other Fermat primes, and not a minimum over arbitrary unconstrained averaging networks.

## Three niche archive joins
- [July HYP-3904 seven-periodic averaging lemma](https://github.com/eliottcassidy2000/math/commit/db95d882b010bba482c32e700dad5a600f74a5dc): exact factor 1/7 survives only with the right commensurate blocks; here the analogous block factor is explicit and the middle mixer budget is an integer congruence.
- [March S11b partition-OCF orthogonality](https://github.com/eliottcassidy2000/math/commit/146b7752ecb3b83cd8fbd742ad015d948df1cd93): rather than enumerate abstract partition types, the cross-incidence multiplicities price the named degrees of freedom.
- [October S44 transfer-order / Pythagorean conic bank](https://github.com/eliottcassidy2000/math/commit/f09f8097d1b83b9f354f9a664f9953091c4e2a61): projective conics and Berggren images are a separate transfer mechanism; here the repeated q-grid has a fully proved ord_p(q) threshold on the p-mixer.
The complement of Weil's forest condition is now a rank-one product with the exact minimum number of named cross-bank corrections. The remaining question is how much the minimum changes if several mixer subsets can overlap and wander outside the original transversal design.
