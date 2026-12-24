# Even defect eigenspaces sharpen the regular quartic fence

Use the notation of [the canonical parity switch](https://github.com/eliottcassidy2000/each-problem/commit/69fe381ad1c4ebd4d9916d9db2dbe7d4c3bcefd3): n≡3 mod 4, skew tournament matrix S, G=S^T S=nI−J+4K after switching, and quartic defect d. Here assume the canonical S is **regular**, so S1=0, K1=0, d=8E with E=Σ_(i<j)K_ij². Everything below pertains to the canonical regular case only.

**Sharper general bound.** If nonzero,

    d ≥ 4(√(n+5)−√2)².

The new input is that all eigenspaces of K on the zero-sum space have even real dimension. Indeed S preserves them by commutation, and on a K-eigenspace of eigenvalue λ inside that space, S²=−(n+4λ)I. The scalar cannot vanish: an eigenvalue −n/4 of the integer matrix K would be a rational noninteger algebraic integer. Thus a positive scalar multiple of S restricts to a complex structure. In particular ||K||op ≤ ||K||F/√2 = √(d/8). Equivalently the characteristic polynomial of K is x times a monic integer square, including all additional zero multiplicities.

For the support step, let h be the number of active vertices of K and m the number of nonzero upper-triangular positions. Every active vertex has support degree at least two by K1=0, so h≤m. Choose a nonzero column v of support ≤2m/h. Both v and Sv are supported within the active vertices, the latter by SK=KS. Put L=||v||₁. The zero diagonal of S gives the improved pointwise bound |(Sv)_i|≤L−|v_i| on the active sites. Squaring and summing gives

    ||Sv||² ≤ (h−2)L² + ||v||² ≤ (2m−3)||v||².

The Gram form on zero-sum v gives the lower bound (n−4||K||op)||v||². Combining m≤d/8 with the even-eigenspace bound yields n+3≤d/4+√(2d), which is the displayed fence.

## The first possible regular defects

At all n≥11 in this congruence class, d≥64 if nonzero. At n=7 the actual regular spectrum of d is {0,48,112}, with counts 240,1680,720 on labeled tournaments.

Here is an all-order proof of the low-energy exclusion. The integer row sums of K are zero, so E≡Σ_(i<j)K_ij=0 mod 2. For E≤6 all nonzero entries must have magnitude one: one magnitude-two entry would need at least four *other* incident unit edges to cancel its two endpoint charges, but there are at most two units in the energy budget. With magnitude-one entries each support degree is even, and incident signs balance at each active vertex. At E=2 this is impossible. At E=4 the support must be a four-cycle with alternating signs, giving simple nonzero eigenvalues +2 and −2, contrary to the even-eigenspace rule.

At E=6 the connected support is either a six-cycle or two triangles sharing their central vertex. The latter has tr(K²)=12 and tr(K⁴)=52 by multiplying its five-point signed matrix (all signs forced up to overall sign by local balance). Since its rank is at most four, the even-eigenspace and trace-zero rules would force the nonzero eigenvalues to be ±√3 each twice, giving tr(K⁴)=36 instead. In the signed alternating six-cycle the kernel on its six active points consists exactly of vectors constant on each alternating triple; this follows from the neighbor equations v_(i−1)=v_(i+1). At every exterior point, the S row restricted to those six sites is in that kernel by SK=KS. For two active sites in the same alternating triple the exterior contributions to their Gram entry are therefore +1 each. The four inside contributions are at worst −4, but this position is required to be −1, since K vanishes there. Hence n−6−4≤−1, or n≤9. The only compatible order with six active sites and n≡3 mod 4 is n=7.

The order-seven replay enumerates all 2^21 labeled boards and filters exactly regular ones before computing E. This finite census is not used for the all-order exclusions.

Historical lenses: [boundary Pfaffians](https://github.com/eliottcassidy2000/math/tree/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/tournament_weil_boundary_pfaffians_20261209), [the degree-parity Gram versus its switching class](https://github.com/eliottcassidy2000/each-problem/commit/69fe381ad1c4ebd4d9916d9db2dbe7d4c3bcefd3), and [the conference Smith ladder](https://github.com/eliottcassidy2000/each-problem/commit/815dd70a57e8ea656b336cc46c1d506acdf7557a). The new obstruction is an integral defect adjacency with spectral multiplicities, not a claimed nonconference Smith law, edit-distance theorem, or general DRT existence result.

```javascript
console.log((()=>{let n=7,q=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)q.push([i,j]);let hist={}; for(let m=0;m<1<<21;m++){let d=Array(n).fill(0);for(let k=0;k<21;k++){let [i,j]=q[k];d[m>>k&1?i:j]++;}if(d.some(x=>x!==3))continue;let S=Array.from({length:n},()=>new Int8Array(n));for(let k=0;k<21;k++){let [i,j]=q[k],x=2*(m>>k&1)-1;S[i][j]=x;S[j][i]=-x;}let e=0;for(let [i,j] of q){let g=0;for(let k=0;k<n;k++)g+=S[k][i]*S[k][j];e+=((g+1)/4)**2;}hist[e]=(hist[e]||0)+1;}return hist;})()); // E=d/8
```
