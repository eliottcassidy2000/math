# The two-wing tournament Smith reduction is a signed-area walk

The [fully random signs comparison](https://github.com/eliottcassidy2000/math/commit/1e69d2a6903ecac89fa92585ed33477e1969cc4c) is not a model of the raw Rule 30 tower. Here is a different exact dictionary that does apply once a particular, expressly randomized Rule 30 sampling is made. It uses the transitivity of one wing, not random orientations within that wing.

Let A be the signed alternating matrix of m fixed anchors, B the m by n matrix of their signs to n totally ordered wing vertices, and T the wing matrix T_ij=sgn(j−i). For even n, T^−1=D T D where D_ii=(−1)^i (multiply, summing alternating signs in the intervals separated by the two indices). In particular T is unimodular over the integers. Integral block elimination gives
```
[ A   B   ]  congruent to  (A + B T^−1 B^t) ⊕ T.
[−B^t T   ]
```
If x_j is column j of B and z_j=(−1)^j x_j, the small alternating matrix is exactly
```
A + Σ_(i<j) (z_i z_j^t − z_j z_i^t).
```
All n eliminated Smith factors are units at every prime. This identity is deterministic for every B: the only nonunit information is the accumulated signed area, not the terminal sum of the cross masks. It holds even when A is not transitive.

## Odd modulus mixing

Fix an odd modulus M and set R=Z/M. If the x_j are independent uniform sign vectors, the z_j are too. The sum and area follow a walk on R^m × ∧²R^m with product
```
(s,c)(t,d)=(s+t,c+d+s∧t).
```
The steps are (z,0), for all sign vectors z. Two signs differing in just one place give horizontal difference 2e_i, which generates coordinate i since M is odd. The commutator of any two elements with those horizontal coordinates has central coordinate 8e_i∧e_j. These generate the entire center, so the steps generate the group. The walk is irreducible. A step then its negative returns in two steps; repeating one fixed step M times also returns. Coprimality makes the finite walk aperiodic, so its law converges exponentially to uniform, including along the even subsequence. The translation by A does not change the uniform alternating law. For fixed m,p,h with p odd this proves exponential convergence of the Smith tail modulo p^h to *size m* alternating Haar, after dropping the n forced unit factors. This is not a size m+n Haar limit. At p=2 the original signed board reduces to I+J, a different law.

## Actual sampling in the single-seed cone

In the physical two-wing fold, edge {−a,b}, for b≥a, reads the right rim at depth a and time b. The right rim evolves by x_j' = x_j XOR (x_(j−1) OR x_(j−2)), with x_0=1 and negative indices zero. Every prefix is periodic from the start (its update is an invertible triangular map). Its least period can at most double on adjoining a new bit. At a bit where it doubles from P to 2P, the new bit flips from t to t+P for every t: the accumulated XOR over P depends only on the already P-periodic prefix and equals one. Thus the first m period-doubling bits give a bijection from times mod 2^m to binary cross masks; recover the time digits inductively, the next pivot choosing between t and t+P. This uses m available jumps, not a claim that the number of jumps is unbounded.

Pick one right-wing vertex uniformly and independently from each successive full block of 2^m times beyond the fixed anchors. The right vertices are automatically ordered, and the cross masks are exactly independent uniform sign vectors. This physical sampler therefore obeys the area law above. It does *not* give a Haar law for consecutive raw right vertices or a center-column randomness theorem.

As a check, with two anchors over Z/3 and before adding the fixed A, the three area residues have counts (8,4,4), (112,72,72), (1600,1248,1248) for n=2,4,6 respectively, by enumerating all sign columns. The finite law is not exactly Haar.
