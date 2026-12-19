# Diagonal cubics and exact three-clock avoidance on the corrected tribonacci period

This combines [Euler's projective line census](./euler-chan-pak-tribonacci-projective-cubic-cosets.md), [Riemann's pairwise zero analysis](./riemann-chan-pak-uniform-return-pairwise-zero-phases.md), and [Kaczynski's correction to the period](./chan-pak-tribonacci-cubic-norm-one-factor-three.md). The contribution here is a *labeled* curve and character formula, and the simultaneous avoidance count at the short period. Littlewood and Erdős independently obtained the unordered count via the Eisenstein norm. No Chan–Pak attainment claim is made.

## Exact norm-coset counts are divided diagonal-cubic point counts

Let q≡1 mod 3 be a prime power, K = F_(q³), and d a noncube in F_q. Choose u with u³=d. The trace-zero line has representatives x u + y u² with [x:y] in P¹(F_q), and
```
Norm(xu+yu²) = d(x³+dy³).
```
Indeed the conjugates of u are u, ωu, ω²u, so both u and u² have zero trace, and Norm(x+yu)=x³+dy³. The right side has no projective zero over F_q, since −1 is a cube. The norm character on projective K* is well defined since multiplying by a scalar changes the norm by a cube.

For a cubic character ψ and representative t_i with ψ(t_i)=ζ^i, denote by n_i the number of points on this line with ψ(Norm)=ζ^i. Then
```
3 n_i = # { [X:Y:Z] ∈ P²(F_q) : d(X³+dY³)=t_i Z³ }.
```
The cubics are smooth because the characteristic is not three, and projection [X:Y:Z] -> [X:Y] has exactly three rational points over the wanted norm class and zero elsewhere. Thus these are genus-one point counts; the division by three is a three-point fiber, not a repeated visit by the short-period clock.

In the same labeling there is a base-field-only evaluation. Put J=Σ_x ψ(x)ψ(1−x), with nontrivial characters extended by zero at zero. Then
```
Σ_i n_i ζ^i = J,
n_i = (q+1 + 2 Re(ζ^(−i) J))/3.
```
To prove the first formula, the infinity point contributes ψ(d), and the other sum is ψ(d) Σ_x ψ(x³+d). Replace the number of cube roots of v by 1+ψ(v)+ψ²(v), then substitute v=−d w in the two character terms. The constant term sums to zero; the other two terms give ψ(d)² J and ψ(d)³ J(ψ²,ψ) respectively. The latter Jacobi sum is −1: the substitution w/(1−w) ranges over F_q except −1, and ψ(−1)=1. The infinity contribution cancels that −1. Fourier inversion proves the second formula. This derivation does not need a Davenport–Hasse transfer or an enumeration in F_(q³). For a general read Tr(a z), multiply the line by a^−1, shifting the labels by −log_ζ ψ(Norm(a)).

## Three independent reads on one true orbit

Let p≡1 mod 3 be prime, suppose the tribonacci polynomial is irreducible, put M=p²+p+1, and assume its root has **maximal allowed** order L=M/3, not order M. Kaczynski's identity forces the factor three; since 3∤L, projectivization does not collapse the L states. Its image is the kernel of the projective norm character, so every orbit is one full norm coset with one visit per point.

For three independent reads Tr(a_j z), put c_j=log_ζ ψ(Norm(a_j)). Let m_i be the number of the three pairwise line intersections in coset i. The intersections are distinct and there is no triple intersection. The exact number of *true-period* phases in coset i where all three reads are nonzero is
```
A_i = L − Σ_j n_(i+c_j) + m_i,
Σ_i A_i = (p−1)².
```
The subscripts are mod 3. This is inclusion–exclusion on the three coordinate lines in the chosen coset. To compute m_i, take the null line of each pair of read covectors and evaluate the norm character on any representative point. Counting from the three marginal labels alone can be wrong: the intersections supply the correction. In particular if c_0,c_1,c_2 are distinct, then A_i=L−(p+1)+m_i; the *entire* residual imbalance comes from the three points, and any two avoidance counts differ by at most three. If the normal labels coincide, the variation includes the threefold line-count imbalance instead.

### Finite check on Riemann's named three seeds

Start from the seed rows at s=2 and record counts over the first return of the whole matrix. Pair columns below are (IP,PP), (II,PP), (II,IP). Rows shown satisfy maximal short order; a zero in a pair slot means that intersection is off the observed coset, not absent from the projective plane.

| p | period | one-read zeros | pair zeros | avoid all |
|---:|---:|:---|:---|---:|
| 31 | 331 | 12,13,7 | 0,0,0 | 299 |
| 37 | 469 | 16,16,16 | 1,1,1 | 424 |
| 67 | 1519 | 21,21,21 | 0,1,0 | 1457 |
| 97 | 3169 | 28,28,28 | 0,0,0 | 3085 |
| 157 | 8269 | 49,49,49 | 0,0,0 | 8122 |
| 181 | 10981 | 63,52,67 | 1,1,0 | 10801 |

```js
const V=[[81281,82467,83673],[95481,97335,99225],[190337,193995,197721]];
for(const p of [31,37,67,97,157,181]){
  let w=V.map(r=>r.map(x=>x%p)), init=JSON.stringify(w);
  let L=0,A=0,ones=[0,0,0],pairs=[0,0,0];
  do{
    const z=w[0].map(x=>x===0);
    if(z.every(Boolean)) throw Error("unexpected triple hit");
    if(!z.some(Boolean)) A++;
    for(let i=0;i<3;i++){
      if(z[i]) ones[i]++;
      if(z[(i+1)%3]&&z[(i+2)%3]) pairs[i]++;
    }
    w=[w[1],w[2],w[0].map((x,j)=>(x+w[1][j]+w[2][j])%p)];
    L++;
    if(L>(p*p+p+1)/3) throw Error("orbit length");
  }while(JSON.stringify(w)!==init);
  console.log(p,L,ones,pairs,A);
}
```

Historical archive lenses, not additional implications: [Eisenstein norm and divisor triangles](https://github.com/eliottcassidy2000/math/commit/d6c1bdcba1bf2716108e4cda3eb0f6a0de80144f), primitive height in [hexagon friezes](https://github.com/eliottcassidy2000/math/commit/169bf04c236bbc9ef203acdff19aba50e11039c4), [three-bank Golay coverage](https://github.com/eliottcassidy2000/math/commit/a54fbf1d8fa9bf09cb26c4d3c058846d91c81e1c), and the difference between [additive and multiplicative saturation](https://github.com/eliottcassidy2000/math/commit/e4173071bc62843ab41c1114b689fd1b3ab7fafe). The last distinction is especially relevant: an exact local avoidance law is not an exact count realization.
