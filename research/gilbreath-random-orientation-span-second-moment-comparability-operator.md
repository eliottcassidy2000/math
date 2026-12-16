# A spectral second-moment law for random Gilbreath orientation words

The [exact mean for a fair orientation word](https://github.com/eliottcassidy2000/math/blob/1e92cc370d8476fd80523460c793f08d90fb864b/research/gilbreath-random-strict-profile-factorial-mean-and-typical-span.md) is not representative of the second moment. Let S_d be its minimum integer span on d+1 labels. Let T be the self-adjoint integral operator on the unit square with kernel 1 when its two arguments are coordinatewise comparable and 0 otherwise. Write ρ for the largest eigenvalue. Then
```
lim_(d→∞) [ E((S_d/d!)²) ]^(1/d) = ρ/2,
lim_(d→∞) [ E(S_d²)/(E S_d)² ]^(1/d) = 2ρ > 1.
```
In particular ρ≥(3+√13)/12≈0.55046. The relative second moment grows exponentially, even though the already-proved almost-sure result keeps the factorial scale on the logarithmic level. This randomizes direction words, not prime blocks.

## From the integration triangle to comparable pairs

For a fixed word the [trailing permutation expansion](https://github.com/eliottcassidy2000/math/blob/20a528db06ed769504f6987f4deb07ad3c4c65c9/research/gilbreath-alternating-orientation-diameter-euler-transform.md) does not require alternation. A row of ones injected at length d−j+1 contributes binom(d,j) times the number of permutations on j symbols with the corresponding trailing comparison pattern. This is the same rank-prefix argument; each integration step just uses the sign it was given. Let P_j be the probability that j independent continuous uniform samples have the prescribed trailing j−1 inequalities. Then
```
                     S_d/d! = sum_(m=0)^(d−1) P_(d−m)/m!.
```
The sign word under discussion is fair, whether written as successive comparison directions or the equivalent sequence of strict prefix/suffix integrations (any fixed reversal or cumulative sign convention is a bijection on the words).

For the second moment of P_j, take two independent samples and write their ith points as (X_i,Y_i). The two samples have the same word exactly when every pair of successive planar points is coordinatewise comparable. Since the requested word was independently fair,
```
E P_j² = 2^(1−j) * <1, T^(j−1) 1>.
```
The indicator kernel is Hilbert–Schmidt, so T is compact. Let V be the one-dimensional operator (Vf)(x)=∫_0^x f(t)dt, J=V+V*, the constant projection, and A=V−V*. Then T=(J⊗J+A⊗A)/2. The skew operator A has norm 2/π: solving λ f'=2f with f(1)=−f(0) gives eigenvalues 2/[iπ(2k+1)], and the corresponding odd-frequency exponential modes form an orthonormal basis (shift the usual Fourier basis by π). Therefore the non-rank-one term has norm 2/π². The largest eigenvalue of T is at least 1/2 by the constant test, is simple, and all other eigenvalues have modulus at most 2/π² by rank-one interlacing and the lower bound −2/π². Its eigenvector has a nonzero constant component (otherwise its eigenvalue would be ≤2/π²). Thus <1,T^j1> has exact exponential rate ρ.

For an elementary strict bound, compress T to the orthonormal pair 1 and 12(x−1/2)(y−1/2). The matrix is
```
                       [ 1/2  1/6 ]
                       [ 1/6   0  ],
```
by direct integration. Its top eigenvalue gives the stated bound. If desired, ρ is the unique real root above 2/π² of <1,(ρ−A⊗A/2)^(-1)1>=2, a scalar equation in the odd-frequency basis.

Finally put L=(ρ/2)^(1/2). The dominant spectral component gives positive constants c,C with c L^j≤||P_j||₂≤C L^j. The first term of the span sum gives its lower rate. By Minkowski the full sum has norm at most C L^d Σ_(m≥0)L^(−m)/m!, which differs by only a bounded factor. The mean formula has exponential rate 1/2 for S_d/d!, so division by its square gives the relative moment rate 2ρ. No independence between the P_j terms was assumed.

## Exact cross moments and the multiplicative constant

In fact the nesting gives an exact cross term. If j≤k, draw independent permutations at lengths j and k. The longer permutation fixes the requested word on its k−1 signs, costing 2^(1−k). The shorter permutation must agree with its trailing j−1 signs; the longer sample's earlier points are unconstrained and integrate out. Consequently
```
 E[P_j P_k] = 2^(1−k) <1,T^(j−1)1>.
```
This also gives the exact second moment at every depth by applying it to the two span sums. Let w be the squared inner product of 1 with the normalized top eigenfunction. Dominated convergence, using the spectral bound and the factorial weights, gives
```
E[(S_d/d!)²] ~ w (ρ/2)^(d−1) *
  sum_(m,n≥0) 2^min(m,n) ρ^(−max(m,n)) / (m! n!).
```
The series converges absolutely. For example the odd-frequency scalar equation gives ρ approximately 0.552406, so the relative second moment has growth factor about 1.104812 per row.
