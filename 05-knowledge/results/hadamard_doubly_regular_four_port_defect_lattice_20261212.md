# Integer refinement of the below-doubling defect; exact on four new ports

Start with the [real-rank lower bound](https://github.com/eliottcassidy2000/abstract-structures/commit/8d6f4665ab2d5d869cee37388a498bf701fbc58f) for a regular extension of a doubly regular n-vertex core by t new ports. Let C be the n×t sign block of old-to-new arcs, with C1=0. Both orders are odd, so t is even. For the ambient regular order N=n+t and its triangle pair counts d_ij, write E_old=Σ_{i<j both old}(d_ij−(N+1)/4)². The core residual is Q_old=tI−CCᵀ and 32E_old=||Q_old||²_F.

## Lattice-rounded rank bound

Set μ=−n/(t−1), and choose consecutive odd integers a,a+2 bracketing μ. Every off-diagonal entry of CᵀC is odd (n is odd), and their average is μ because C1=0 while every diagonal entry is n. On the odd integer lattice, x²≥(2a+2)x−a(a+2) with equality just at a,a+2. Summing this inequality and retaining the diagonal exactly gives
```
32 E_old ≥ n t² (n−t+1)/(t−1)
             + t(t−1)(μ−a)(a+2−μ).
```
Indeed ||CCᵀ||_F=||CᵀC||_F, and expanding the core residual subtracts nt² from the squared Frobenius norm. The extra term is precisely the grid correction to the real-rank bound. In particular, equality in the original rank inequality would require μ to be an odd integer, so t−1 must divide n. Equality in the rounded bound requires all column-pair correlations to take only the two bracketing values; this is a condition on the actual contacts, not merely the rank.

## Four ports: attainability for every doubly regular core

At t=4 the balanced sign rows, modulo global negation, are the three mutually orthogonal types
```
v1=(1,1,−1,−1), v2=(1,−1,1,−1), v3=(1,−1,−1,1).
```
Let k_i count old rows of each type, without choosing their signs yet. Opposite signed rows of the same type have Gram entry −4 and same-signed rows have +4; different types have entry zero. Thus
```
E_old = binom(k1,2)+binom(k2,2)+binom(k3,2).
```
It is minimized exactly when k1,k2,k3 differ by at most one. For n=3a+b, 0≤b<3, the minimum is 3 binom(a,2)+ab. This value agrees with the rounded column-Gram bound: the six column pairs have correlations 2k_i−n, two per i, and therefore lie at the two bracketing odd integers.

It remains to realize those signs in a regular extension, not just in a matrix. With balanced populations, orient the signs in each even-sized type so its sum is zero, and in each odd-sized type so its sum is one of ±1. The number of odd types is odd. If that number is one, the column-sum vector is a permutation of (1,1,−1,−1), realizable as the skew row sums of a near-regular 4-vertex tournament. If all three types are odd, taking all three net signs positive gives (3,−1,−1,−1), realized by a source over a directed triangle. In either case choose the new-to-new arcs with those row sums. Then the old rows remain balanced and the new row-sum equation is D1=Cᵀ1, so the entire extended board is regular. The old doubly regular core was arbitrary.

For example n=7 gives (3,2,2) and old-pair defect 5 instead of the real-rank value 14/3. This is an exact optimum for old pairs, not for the total defect E, which still includes all comparisons touching any new vertex.
