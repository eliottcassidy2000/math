# The balanced skew norm at order ten, and a mod-two forest dictionary

2026-12-12. This extends [Kaczynski's order-eight and missing-matching theorem](kaczynski_carousel_norm_stability_and_even_matching_extremizer_20261212.md). An independent rational certificate settles **n=10** (also obtained by [Kaczynski's separate weighted-order certificate](kaczynski_balanced_even_norm_order_ten_and_matched_equality_20261212.md)): the exact maximum is $2\cot(\pi/10)$, attained by the even carousel. This is a finite norm theorem, not a proof about all even orders or an absolute shtuka.

## Turn an orientation search into an ordering search

**Fixed-support lemma.** For every simple support graph G, the maximum operator norm over its real skew edge fields with entries in [-1,1] is the maximum over orientations induced by a total order on G (orient every present edge forward in a total order). No balance is required for this relaxation. To see it, write the operator norm as the maximum of $u^TAv$ over unit real u,v and put $z_i=(u_i,v_i)$. Then
$
u^TAv\le\sum_{ij\in E(G),i<j}|\det(z_i,z_j)|.
$
Choose the sign of each nonzero z_i so its angle lies in [0,π), and sort those projective angles (zero vectors and ties are harmless). The right hand side is exactly the bilinear form of the forward orientation applied to the reordered, switched vectors, with the same unit norms. The opposite inequality is immediate. Moving the first vertex in a total order to the final position reverses exactly its incident arcs, which is diagonal sign conjugation. Thus fixing one vertex first loses no spectral possibilities. The invariant is the norm of a marked skew field; this is not a quotient of the A000568 isomorphism classes.

## Exhausting only the dangerous missing forests

The balanced skew cube has integral vertices and the zero edges of each vertex form a forest: a cycle of nonsaturated edges allows a signed circulation perturbation; on a forest, peeling leaves gives integral free entries because the saturated entries are integers. The norm is convex, hence maximizes at a vertex. At even n, every zero degree is odd, since every nonzero degree is even by balance. At n=10, write Z for that zero forest and e for the number of nonzero unordered edges. Squared norm is at most e because nonzero skew singular values occur in pairs. For e≤37 this is already strict against $4\cot^2(\pi/10)=20+8\sqrt5$. For e=40, Z is a perfect matching. By the missing-matching theorem its norm is at most the carousel bound. Equivalently Euler's weighted arctangent formula gives $5\arctan(2/L)=\pi/2$ on the five pairs.

There are just four remaining zero forest types, as follows from the excess degree (2|E(Z)|-10) above the baseline all-ones vector. At e=39 there is one degree-three hub. At e=38 there is either one degree-five hub, or two degree-three hubs; the latter are adjacent or in disjoint stars because every other vertex is a leaf. Unused vertices form isolated pairs.

| Zero forest type | Distinct ordered masks with vertex 0 first |
| --- | ---: |
| Star with three leaves and three pairs | 1,260 |
| Star with five leaves and two pairs | 378 |
| Adjacent degree-three hubs and two pairs | 11,340 |
| Disjoint three-leaf stars and one pair | 5,040 |

For all **18,018** masks the oriented support S satisfies $123I+20iS\succ0$, so $\|S\|<123/20<2\cot(\pi/10)$. The spectrum of iS is symmetric, so positivity tests both ends. The replay below uses integer Bareiss pivots, which are the leading principal determinants by the fraction-free Schur complement identity. It checks exact divisibility at every update; no floating-point norm comparison is used. The carousel $a_{x,x+j}=+1$ for j=1,…,4, $a_{x,x+5}=0$, with opposite signs for the other arcs, is balanced and its first Fourier mode has absolute eigenvalue $2\sum_{j=1}^4\sin(2\pi j/10)=2\cot(\pi/10)$.

## A second read: zero components give exact 2-rank

For any integral balanced skew vertex at even order n, let Z have c components. Then
$
\operatorname{rank}_{\mathbb F_2}(A\bmod 2)=n-c-(c\bmod2).
$
Indeed the unsigned mod-two incidence B of the zero forest has full column rank and $A=BB^T+\mathbf1\mathbf1^T\pmod 2$ because each zero degree is odd. Also $B\mathbf1_{n-c}=\mathbf1_n$. Thus $A=B(I+\mathbf1_{n-c}\mathbf1_{n-c}^T)B^T$, whose rank is the inner rank by injectivity and surjectivity. The all-ones direction is killed exactly when $n-c$ is odd, i.e. c odd. The kernel consists of vectors constant on each zero component, plus (only when c is odd) their translate by a checkerboard coloring of all zero components: the latter gives $B^Tx=\mathbf1$. This exact arithmetic read is independent of orientations. At n=10 the matching gives rank four and all four other masks give rank six; the rank alone does not certify the required real norm gap.

## Archive recombination

- [March swap involution and the order-eight cycle correction](https://github.com/eliottcassidy2000/math/commit/58028fa23f45ca4dd4f98784760129c63246e469): move the labeled seam explicitly before discarding equivalent cases. Here cyclic recutting is diagonal conjugacy, not arbitrary permutation of a fixed orientation.
- [June Collatz rapidity conservation and defect](https://github.com/eliottcassidy2000/math/commit/420295b08067e03a46efcee31b95f852da3ac0df): separate the exact baseline before estimating the residual. Here the odd zero degree baseline leaves just two excess-degree regimes above the trace cutoff.
- [September empty-core gcd boundary and quartic stability](https://github.com/eliottcassidy2000/math/commit/c3f620d8f6509f75a59bc0fbc8e28931017287fc): use an exact arithmetic boundary instead of treating a small numerical gap as evidence. Here the witness is a rational test point and positive integer minors. These are proof design transfers, not implications for Collatz or the quartic problem.

The all-order next test is whether the fixed-support ordering bound is already ≤ the carousel norm for every odd-degree zero forest close enough to pass the trace cutoff. A failure of that bound would not refute balanced extremality: the relaxed transitive orientations need not admit balancing switches. Hadamard's graphon determinant bound and Euler's rigidity exponent address different invariants; neither replaces this finite test.

## Standalone replay (Node JavaScript)

```js
const patterns = [["star3",[[0,1],[0,2],[0,3],[4,5],[6,7],[8,9]]],["star5",[[0,1],[0,2],[0,3],[0,4],[0,5],[6,7],[8,9]]],["double",[[0,1],[0,2],[0,3],[1,4],[1,5],[6,7],[8,9]]],["two",[[0,1],[0,2],[0,3],[4,5],[4,6],[4,7],[8,9]]]];
const n=10, ix=(i,j)=>{if(i>j)[i,j]=[j,i];return i*(19-i)/2+j-i-1;};
function positive(mask) {
  // Gaussian-integer fraction-free elimination of 123I+20iS.
  const a=Array(n*n).fill(0n), b=a.slice();
  for(let i=0;i<n;i++){
    a[i*n+i]=123n;
    for(let j=0;j<i;j++)
      if(Math.floor(mask/2**ix(i,j))%2===0)b[i*n+j]=-20n;
  }
  let prev=1n;
  for(let k=0;k<n;k++){
    const piv=a[k*n+k];
    if(piv<=0n)return false;
    for(let i=k+1;i<n;i++)for(let j=k+1;j<=i;j++){
      const x=i*n+k,y=j*n+k,z=i*n+j;
      const u=piv*a[z]-a[x]*a[y]-b[x]*b[y];
      const v=piv*b[z]-b[x]*a[y]+a[x]*b[y];
      if(u%prev||v%prev)throw Error("non-exact division");
      a[z]=u/prev;b[z]=v/prev;
    }
    prev=piv;
  }
  return true;
}
function run(print) {
  for(const [name,edges] of patterns){
    const p=Array.from({length:n},(_,i)=>i), seen=new Set();
    function visit(k){
      if(k===n){
        const mask=edges.reduce((v,[i,j])=>v+2**ix(p[i],p[j]),0);
        if(seen.has(mask))return;
        seen.add(mask);
        if(!positive(mask))throw Error(name+" "+mask);
        return;
      }
      for(let j=k;j<n;j++){
        [p[k],p[j]]=[p[j],p[k]];visit(k+1);[p[k],p[j]]=[p[j],p[k]];
      }
    }
    visit(1);print([name,seen.size]);
  }
}
run(row=>console.log(...row));
```
