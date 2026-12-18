# At finite radius the fourth chord layer can exactly cancel the endpoint cross term

The [limiting two-endpoint Hamilton law](https://github.com/eliottcassidy2000/math/blob/2c227613f133f04efac50f2e4a1fdc24237d60fe/research/chord-disk-hamilton-endpoint-product-law.md) has upper endpoint 4. At finite R the maximizing single-hub board is the full disk D_R, since adding a cell swaps a BA to AB, increases the positive gap polynomial by at least 1 and decreases the adjacency correction by at most 1. In fact the increase is strict: if both external adjacent AB pairs disappear, those named endpoints each have a larger-gap contribution after the swap.

Put n=R−1 and i_k=⌊√(2Rk−k²)⌋+1. Let H_R be the maximum at fixed radius in this strict single-hub family. At sufficiently large R,
```
4 − H_R/4^(n−1)
   = 2^(3−i_1) + 2^(2−i_2) + 2^(1−i_3)
     + (2^(−Δ−1)−1)·2^(−2f) + O(2^(−i_5)),
f=⌊√(2R−1)⌋,  Δ=⌊√(8R−16)⌋−2f.
```
The fourth-order coefficient is exactly 0, −1/2, or −3/4. Thus an actual finite-radius register removes the apparent fourth-scale term on specific integer radii. This is a ceiling for the named board construction, not the Chan–Pak spectrum.

## Read the two bits before taking their product

At row i in D_R, exactly R−⌊√(R²−i²)⌋ B's have appeared. Strip the compulsory initial B and final A. Interior B number k is inserted after exactly i_k−1 A's, just before the first row that cannot stay within the circle with only k total B's spent. Its zero-indexed position is i_k+k−2. Since D_R is transposition-invariant, the reverse-complement suffix gives the identical endpoint register. Taking both windows to length n in the [product approximation](https://github.com/eliottcassidy2000/math/blob/2c227613f133f04efac50f2e4a1fdc24237d60fe/research/chord-disk-hamilton-endpoint-product-law.md) gives
```
4−H_R/4^(n−1)=4s−s²+O(2^(−n)),
s=Σ_(k=1)^4 2^(2−k−i_k)+O(2^(−i_5)).
```
Indeed the error tail after the fifth position is bounded by a geometric series, and truncating binary digits at n loses ≤2^(1−n). Only s's first digit squared contributes at the fourth-layer scale; its product with the second digit decays like 2^(−(√2+2)√R), faster than the fifth-layer scale 2^(−√10√R). The circular endpoint supplies the fourth term 2^(−i_4), while the square supplies −2^(−2f).

Write D=2R−1−f², so D is an integer between 0 and 2f. Since i_4=1+⌊√(4f²+4D−12)⌋, for f≥4 the exact phase law is
```
D in {0,1,2}  => Δ=−1, cancellation
3≤D≤f+3      => Δ=0,  residue −1/2
f+4≤D≤2f     => Δ=1,  residue −3/4
```
The first infinite cancellation families are R=(f²+1)/2 for odd f and R=(f²+2)/2 for even f. The cancellation is between a new boundary digit and the interaction of two old digits, not a missing boundary cell.

## Finite-radius upper-tail crossover for the named endpoint cylinders

Fix a nonnegative integer t and let d=i_1−1−t. Among otherwise uniform Dyck interiors, require the first d letters all A and the last d all B. Their exact probability is B(N,d,d)/C_n at N=2n−2d, with B from the [paired ballot law](./chord-disk-catalan-loss-and-exact-collatz-descent.md). Because d/√n→√2, reflection and the central binomial ratio give
```
B(N,d,d)/C_n ~ n(1−e^(−2))2^(−2d).
```
This is not the independent-prefix approximation (d+1)²2^(−2d): the finite bridge contributes the ratio (1−e^(−2))/2. Conditioned on that cylinder, the first additional t+1 letters at each end converge jointly to independent fair bits. Indeed every specified pair of finite continuations replaces B(N,d,d) by B(N−j−k,d+u,d+v) for bounded j,k,u,v. Central binomial asymptotics for the two terms of the reflection formula show their ratio tends to 2^(−j−k): the reflected factor is still 1−e^(−2).

The principal left violation happens exactly when all t+1 further left letters are A, and similarly on the right. Other violations tend to zero even under the rare cylinder conditioning. Under the condition fixing the two words of length d, the fair middle bridge has validity probability Θ(n^(−1/2)). At a left near-endpoint violating row with k_i≥2, i>√(4R−4), so at least i−d≥(2−√2−o(1))√R additional A's are required. For i≤δR, the k_i≤δ i bound gives at most 4δ(i−d) down letters in that additional segment. The entropy bound is then exp(−c√R), up to a polynomial. Use transposition for the other endpoint; interior violations force a linear excess just as before, and the prescribed endpoints remove only O(√R) bits. Consequently the allowed fraction of this cylinder tends to
```
(1 − 2^(−t−1))².
```
For d≥i_1 the allowed fraction is exactly zero. This finite-cylinder result is a crossover complement to the fixed-window limiting upper tail, not an assertion that every Hamilton value within the window is attained.

## Links across the archive

- [Sharp upper-tail law](./chord-disk-hamilton-endpoint-product-sharp-upper-tail.md) takes radius to infinity before shrinking the window. Here the radius itself sets the finest possible nonempty upper window.
- [Exact chord rejection and Collatz carry](./chord-disk-catalan-loss-and-exact-collatz-descent.md) uses the same row indices to price lost parity words; the quadratic correction here is a Hamilton readout, not a Collatz step.
- [First-25 dyadic aliases and shared Gaussian factors](./gauss-circle-shared-radius-three-factor-dyadic-collision.md) illustrate why one register can hide marked information. Here the lost fourth-scale term is provably the cancellation of two specified contributions, recoverable from the radius slack D.
