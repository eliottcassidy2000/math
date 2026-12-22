# Which weighted ternary spine neighbors recover a unit?

Extends [Neményi's weighted metallic-spine gluing theorem](https://github.com/eliottcassidy2000/math/blob/0f27d826628f2155af4dc2cb2d6b9590841374a3/research/nemenyi-weighted-metallic-spine-smith-and-copy-gluing-threshold.md) by a short-vector invariant. Let E=Z⊥T_k, T_k=tridiag(-1,c,-1), c≥3, and suppose 3 does not divide det T_k. For each a in F3^k let L_a be the charge-zero sublattice z+a·x=0 mod3. Besides the obvious alternative of enlarging to E, whenever a second index-three integral enlargement exists, it contains at most one antipodal pair of unit vectors. The count of weight rows a producing that pair in the second enlargement is as follows (k≥1, and binom(r,2)=0 for r<2):
```
c=3: 2(k−2)_+ + 2(k−5)_+ + 12 binom(k−3,2) + 2(k−1)
c=4: 2(k−2)_+ + 4 binom(k−1,2)
c=5: 2k + 2(k−1)
c=8: 2k
other c: 0
```
These are labelled charge rows, not counts up to lattice isometry.

## Neighbor criterion

Normalize the dual of the charge modulo 3 to v=(1,T_k^(-1) a). Any index-three integral enlargement other than E contains y/3 with y congruent to a nonzero multiple of v modulo 3. This follows by pairing y with L_a modulo 3, using 3 not dividing det E. If v has nonzero norm modulo 3 there is no such vector of integral norm. Otherwise lift it to an integral representative v' with norm divisible by 9 by adjusting the first coordinate by a multiple of 3. Then L_a+Z(v'/3) is integral of index three and is the only other choice: fixing y mod3 to v, the condition y²=0 mod9 fixes the correction by 3 times exactly one coset of L_a in E. The canonical E has just its Z unit pair, which is not in L_a and cannot belong to the other enlargement (the intersection is exactly L_a).

In particular an actual unit of the other neighbor is exactly a norm-nine vector y=(z,x) of E with y mod3 a nonzero multiple of v. Its norm condition automatically gives the right index-three lift. Normalize the sign to z≡1 mod3; possibilities are z=1 or -2, so x has norm 8 or 5, respectively. Every x coordinate lies in {−1,0,1}: write Q_c(x)=(c−2)sum x_i²+sum (x_i−x_(i+1))² with endpoints zero. If some coordinate has absolute value at least two, either a jump has size at least two, contributing at least 6 to the difference term by total variation, or both approaches to that coordinate include unit-size coordinates, contributing at least 6 to the mass and 4 to the differences. In either case Q_c≥10. Ternary reductions therefore determine x uniquely, hence also z and the unit pair.

## Literal signed-run census

For a vector on {−1,0,1}, let ell be its number of nonzero entries, R its number of constant-sign runs, and s its number of adjacent opposite-sign transitions with no intervening zero. Then Q_c=(c−2)ell+2R+2s.

- c=3: norm 5 gives a single length-three run. Norm 8 gives a single length-six run, two separated runs of total length four, or two adjacent opposite singletons. Two separated runs have three length allocations, four sign choices, and binom(k−3,2) zero allocations after reserving an internal zero.
- c=4: norm 5 is impossible. Norm 8 gives a contiguous run of length three or two separated singletons.
- c=5: norm 5 gives a singleton and norm 8 a contiguous run of length two.
- c=8: norm 8 gives a singleton. No other c gives either norm.

At c=3, the nonsingular lengths k are the even ones. T_k modulo 3 is split, pairing the two parity classes with a nonsingular cross block. The total number of charge rows with an alternative enlargement is therefore 3^(k−1)−3^(k/2−1), the nonzero-norm level count of a split form. The unit-bearing proportion is exponentially small as k grows. Literal unsigned counts at k=2,4,6,8,10 are 2,10,56,152,296, matching all ternary vectors in those lengths. This is a local integral-neighbor result, not a claim that these determinant-D neighbors are unimodular.
