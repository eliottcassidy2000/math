# The equal-cap Helly obstruction works at every fixed integral mass

This closes the fixed-mass question in [the growing-mass obstruction](https://github.com/eliottcassidy2000/math/blob/0a67dc732c9acedf8b4b69f73a1fe1db5b1298fd/research/arithmetic-tensor-unbounded-helly-every-integral-mass.md). Let p be any odd prime, D=(p−1)/2, and fix an integer mass m>=2, independent of p. On the finite p-clock use one marked frequency from each conjugate pair and the D equal upper leakage caps
```
L = −(1/2)log(1 − [2(m−1)/m²](1+cos(3π/p))).
```
Among nonconcentrated integral measures, all D constraints are infeasible but deleting any one makes them feasible. Thus the minimal infeasible family has unbounded size at *every fixed mass*. The label marks are formal singleton comparisons on inversion pairs, not arithmetic data about prime gaps.

## Two sites; and a tilted Parseval argument for all m>=4

For a one-outlier at distance d, exactly one pair of frequencies has centered residue ±D under multiplication by d; it violates the cap. All others obey it since their absolute centered residue is at most D−1. Choose d so that any prescribed missing pair hits ±D. Two-site distributions with other weights only increase all deficiencies at the same separation.

For three or more occupied sites let n_j be the total mass product on unordered pairs at unsigned distance j, and P=Σ_j n_j. Define t_j(k)=1−cos(2πjk/p), V(k)=Σ_j n_j t_j(k). Squared modulus before normalization is m²−2V(k). On the full frequency group the nonnegative weight t_a(k) has mean 1; by orthogonality, E[t_a t_j]=1 when j differs from a, and 3/2 when j=a. The tilted average is therefore
```
E[t_a V]=P+n_a/2.
```
If m>=4 and P>=2m−2, ordinary averaging already gives a frequency of value at least 2m−2. Otherwise P=2m−3, the unique minimum mass pattern (m−2,1,1), and some n_a>=m−2>=2. Its tilted average gives the same bound. Both exceed the allowed (m−1)(1+cos(3π/p)). This removes the dependence of the mass on the prime size.

## Mass three: a centered carry must occur

For p<=7 and three distinct atoms, the largest V is at least its average over nonzero frequencies, 3p/(p−1)>=3.5. At p<=7 this exceeds the allowed 2(1+cos(3π/p)), which is <2.5. Now take p>=11 and translate the three sites to 0,a,b. For centered residues A=<ka>, B=<kb> in [−D,D],
```
|1+exp(2πi A/p)+exp(2πi B/p)|²−1
 = 8 cos(πA/p)cos(πB/p)cos(π(A−B)/p).
```
The first two cosines are positive. A centered carry |A−B|>p/2 therefore gives squared modulus <1, while the caps require at least 9−4(1+cos(3π/p))>1.

Suppose no carry exists. Then the centered sawtooth s on C_p obeys s(ka)−s(kb)=s(k(a−b)) for every k. If two of a,b,a−b coincide up to sign, the set is affinely equivalent to {0,1,2}. Take k=ceil(p/3) in that chart: s(k)=k, s(2k)=2k−p, and the carry occurs. Otherwise the three frequency directions are all distinct modulo sign. Fourier transform the sawtooth identity at frequency a. Its left a-term has modulus p/[2sin(π/p)]; the other two terms have moduli p/[2sin(jπ/p)] for distinct centered absolute residues j>=2. Indeed differentiating the finite geometric sum over [−D,D] gives |ŝ(t)|=p/[2|sin(πt/p)|] for t≠0. But
```
1/sin(2π/p) + 1/sin(3π/p) < 1/sin(π/p)   (p>=11),
```
contradicting the triangle inequality. To see the strict inequality, put x=π/p<.3 and divide by csc(x); the result is at most 1/1.91+1/2.64<1 from sin(2x)/sin(x)=2 cos(x) and sin(3x)/sin(x)=3−4 sin²(x). This completes the fixed-mass result.

The same carry reasoning explains the small Fano exception to the stronger squared-modulus-<1 claim: at p=7, triples equivalent to {0,1,3} need not carry. Their squared modulus still violates the caps used here. None of this combines selected orbit minima from different measures.


## Corollary: a short all-odd-groups proof for mass at least four

The tilted average proof uses only character orthogonality and the absence of order-two differences. It therefore works without change on every odd finite abelian group. Any measure on at least three sites has a character with V>=2(m−1) once m>=4. A one-outlier of separation order q has worst V=(m−1)(1+cos(π/q)), because its evaluation over all characters runs through all q-th roots of unity. This is strictly less than 2(m−1), and strictly increasing in q. A larger two-site minority weight worsens the same comparison. Thus the only all-frequency minimax shapes at every mass m>=4 are one-outliers separated by an element of the smallest nontrivial order. This proves the later-mass portion of [Shannon's independent classification](https://github.com/eliottcassidy2000/math/blob/d1c8ebcae10f09673e98582fe9bf7a4602e65977/research/shannon-arithmetic-tensor-all-odd-groups-minimax-exact-fano-classification.md) by one tilted moment; the prime-clock mass-three proof above does not require their spectral classification.
