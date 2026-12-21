# Thirty-six forbidden cuts are necessary and sufficient in the ten-site linear proof

[Euler's rank-free ten-site rigidity argument](https://github.com/eliottcassidy2000/math/blob/a6fcdb3e6c09eaccb725b88cb50257ee63b486d8/research/two-hidden-pairs-ten-sites-excluded-layer-fourier-proof.md) uses the whole forbidden size-four cut layer. After retaining the three binding comparison families and the empty and singleton cuts, exactly **36 prescribed four-cut values** suffice for the linear argument. Fewer cannot suffice from this information alone. The construction uses 28 anchor-pair quartets and eight cyclic triples.

Use the same Fourier residual notation: d_ij indexed by the omitted pair, t the coefficient of full weight, D=Σd_ij, B=t+D, r_i=Σ_j d_ij. The three families pin the coefficients through weight six to one common constant. Subtracting that constant leaves exactly the 45 pair coefficients and t. The empty cut fixes the common Fourier constant uniquely, rather than constraining this residual. Singleton cuts force r_i=B/2. After these constraints a four-cut S tests
```
Σ_(ij⊂S) d_ij = 3B/4.
```

## The 36 prescribed tests

Choose two anchors a,b and label the other eight cyclically. Test all {a,b,i,j} with i<j in the remaining eight. Put s_i=d_ai+d_bi, S₀=Σ_i s_i and K=3B/4−d_ab. Then d_ij=K−s_i−s_j. The singleton equation at i now reads
```
B/2 = 7K−5s_i−S₀.
```
All s_i therefore have a common value s. The sum of the two anchor degrees gives d_ab=B/2−4s, so K=B/4+4s. Substituting gives s=−B/12, d_ab=5B/6 and d_ij=B/12 on the other eight.

Write z_i=d_ai−d_bi. The anchor degree difference gives Σ_i z_i=0. For each of the eight cyclic triples {i,i+1,i+2}, take that triple together with a. Its three internal non-anchor edges sum to B/4, and its three a-edges sum to −B/8+(z_i+z_(i+1)+z_(i+2))/2. Thus the eight new tests give
```
z_i+z_(i+1)+z_(i+2)=5B/4   for all i mod 8.
```
Sum over i to get B=0. Subtract adjacent equations to get z_i=z_(i+3). Since gcd(3,8)=1, all z_i agree, and the zero sum gives z_i=0. This forces every d_ij to vanish, and then t vanishes. The empty-cut test eliminates the remaining Fourier constant.

## Minimality and scope

There are 46 residual real coordinates. The ten singleton constraints are independent: a dependence with coefficients λ_i first has Σλ_i=0 by comparing the t-coefficient, then λ_i+λ_j=0 for every pair, hence is zero. The residual dimension after singleton tests is 36. Each four-cut read contributes at most one scalar relation, so fewer than 36 leave a nonzero signed residual. This is sharp for the stated **linear** observation problem; it is not a lower bound on certificates exploiting nonnegativity or other tests.

The two-anchor system is an exact sparse witness set, analogous to the [named-pivot recovery test in the Ye–Zhang paper crosswalk](https://github.com/eliottcassidy2000/math/blob/35818da3eede0d76e57b9dca09144cc9be4a7069/research/heraclitus-ye-zhang-polynomial-factorization-reading-and-one-excess-partitions.md). Here no random row selection or arithmetic factor oracle is required once the lower Fourier coefficients and singletons are signed and fixed.
