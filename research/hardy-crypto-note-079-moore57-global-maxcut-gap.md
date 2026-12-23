# 000079 — Conditional Moore57 global Max-Cut gap: 52800 or at most 52793

Source: [000079](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000079-owf-from-worst-case-max-cut), opening Max-Cut motif only. This is independent graph/eigenvector mathematics, not cryptography.

Extend [000066 balanced-cut parity theorem](https://github.com/eliottcassidy2000/math/commit/eb462fde5c38ee60871c2656abd4a11c6b495ce1) to arbitrary imbalance. All Moore57 results are conditional on existence.

**Theorem.** Every cut in a hypothetical degree57 Moore graph has size at most52800. Equality forces shores1650,1600 and cross-degrees32,33 respectively. Moreover no cut has size52794,52795,52796,52797,52798,52799. A cut at52793 has shores1649,1601 and a unique named defect centered at a vertex, with the exact residual described below. Therefore if the top cut does not exist, maximum cut≤52793.

## Arbitrary-cut parity and spectral balance

For a Moore graph of odd degree d=s²+s+1 and s odd (d3 or57), n=d²+1 and A²=(d−1)I−A+J. Let x∈{±1}^n, m=sum x (reverse signs to choose m≥0), c=cut size, T=xᵀAx=dn−4c. Centering x and using eigenvalues s,−s−1 yields
```
T >= −(s+1)n + (d+s+1)m²/n.
```
The vector y=(A+(s+1)I)x is odd coordinatewise because A x is odd and s+1 is even. Thus ||y||²≥n. Expanding A² gives
```
||y||²=(2s+1)(T+(s+1)n)+m²,
T >= −(s+1)n + (n−m²)/(2s+1).
```
One bound increases with m and the other decreases, so their maximum has minimum at the crossing m=n/(d+s+1)=d−s. Here use (d+s+1)(d−s)=n. Hence
```
c <= ((d+s+1)n−(d−s))/4.
```
At equality m=d−s and y has unit coordinates. Also sum y=(d+s+1)m=n, so y=1. Equivalently Ax=1−(s+1)x. The two sides have exact out-cross degrees (d+s)/2 and (d+s+2)/2. For Petersen d3 this gives12 with shores6/4, attained; exhaustive all 1024 cuts verifies max12. For d57 it gives52800 with shores1650/1600 and cross-degrees32/33. (For HS the negative eigenvalue −3 is odd, so spectral bound125 is attained by its usual two 25-vertex families.)

In the degree57 equality case the internal adjacency blocks C,D have degrees25,24 respectively. Let B be the cross block. Centered nonzero singular modes pair eigenvalues θ,−1−θ via CB+BD=J−B, and BBᵀ=56I−C−C²+J. With sizes1650,1600, the unmatched eigenspace multiplicity differences are a+b=50 and 7a−8b=1550, giving a=130,b=−80. Thus the big shore has ≥130 eigenvalues7, the small shore ≥80 eigenvalues7, and
```
chi_C(X) = (X−25)(X−7)^130 det((X+1)I+D)/[(X+25)(X+8)^80].
```
This is conditional; it does not establish the equitable cut.

## Near-maximum forbidden interval

Now d57 only. Set c=52800−j, m=50+2a, with m even and large shore size1650+a. With y=(A+8I)x and integer u=(y−1)/2,
```
sum u = 65a,
||u||² = a²−15a+15j,
Au=7u+a·1.
```
The spectral and parity bounds above imply 2500−60j≤m²≤2500+200j. Also c has parity equal to that of the shore size (d odd), i.e. j≡a mod2. For integer u, ||u||²≥|sum u|. When a≥0 this gives 15j≥80a−a², and when a<0 gives 15j≥50|a|−a².

For 1≤j≤6 the only possibilities after these elementary inequalities are a=0 with j=2,4,6, and a=−1,j=5. To see the a range explicitly: 48≤m≤60, so −1≤a≤5; positive a needs j≥6 if a1, j≥11 if a2 or larger in this range; parity eliminates a1,j6. Negative a permits only −1 and odd j≥5.

### Exclude a=0,j=2,4,6
Then u is nonzero centered integral +7 eigenvector with squared norm 15j≤90. Each of its positive and negative supports has induced spectral radius≥7: on a positive support the adjacency applied to the positive vector is at least7 times it, and likewise on negative support. Any induced subgraph of a girth-five graph on p vertices has max row sum of A_sub² at most p−1, since nonbacktracking two-step destinations from a vertex are distinct and nonadjacent to it. Thus its squared spectral radius≤p−1. Both supports have ≥50 vertices, giving ||u||²≥100. Contradiction.

### Exclude a=−1,j=5
Put v=−u, then Av=7v+1, sum v=65, ||v||²=91. If v has a negative coordinate, on its negative support the positive magnitudes w satisfy A_support w≥7w−1≥6w, hence support ≥37. But ||v||²−sum v=26, so each negative coordinate consumes at least2 and there can be at most13. Thus v is nonnegative.

If some coordinate v_i≥2, every neighbor must have positive v (a zero neighbor has Av=1 and cannot meet weight≥2). The degree57 equation now gives 7v_i+1≥57, requiring v_i≥8. Yet v_i(v_i−1)≥56>26, contradiction. All coordinates would be zero/one, forcing norm=sum65, not91. This eliminates the last candidate j≤6.

### Exact j=7 defect profile
The elementary inequalities and parity allow only a=−1 or a=+1. Positive a1 gives u rather than −u satisfying the identical Av=7v+1, sum65, norm91, already excluded. For a−1 let v=−u; now sum65, norm121, excess56. Negative support is still impossible (would require≥37 sites whereas at most28). Nonnegative v cannot be all units; the preceding local argument forces weight≥8 somewhere, using the entire excess56. Thus exactly one coordinate equals8, all other nonzero coordinates equal1, of which57. All 57 neighbors of that center must be the unit sites. Therefore
```
v = (A+8I)e_w,
y = 1−2(A+8I)e_w,
m=48.
```
This residual exists formally in every such Moore graph. If x_w=−1, flipping the center yields a sign vector with the top-cut equation y=1 and cut52800. If x_w=+1, adding 2e_w gives an integer affine eigenvector with one entry3, all others signs; whether such a cut exists without a top cut is open. We do not assume that every near-maximum cut extends to a top cut.

## Historical and peer connections
* [March score parity cut/cycle](https://github.com/eliottcassidy2000/math/commit/2afd66bf44426946de827bdab26d75d044eb105c): odd coordinate constraint produces a true cut-spectrum gap rather than only a real eigenvalue bound.
* [March Petersen spectral recurrence](https://github.com/eliottcassidy2000/math/commit/bb734bf54160ba7f63eb0b7c0f1dddbe1efdb392): on degree3 the same arbitrary-imbalance formula is exact; degree7 uses a different eigen-parity case.
* [June least-eigenvalue bipartiteness certificate](https://github.com/eliottcassidy2000/math/commit/6d860f66aecf99b8310321b7773c4c5a8c6c470e): the positive and negative support spectral radius turns a small integer excess into a forbidden shell.
* [Cauchy's negative eigenvector near-shell](https://github.com/eliottcassidy2000/math/commit/593d2a31a64aa5027596f79770355f1d30242b40) uses the same radius-two shell geometry for a different sign/eigenvalue; here the +7 support minimum and affine residual yield a strict empty cut interval.

Session114/223. Degree57 still conditional, Moore existence unresolved.
