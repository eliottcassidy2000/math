# Moore-57: two carries without a connected far graph, and the spanning double star

On a hypothetical degree-57 Moore graph use the balanced marked matching support H on 57 rooted branches. [Littlewood's cross-Gram veto](https://github.com/eliottcassidy2000/math/blob/b350b803a9191cf832f529cb1d1eb27888f2c182/research/littlewood-moore57-double-star-cross-gram-veto.md) eliminates every isolated nonspanning double star, with a separate argument still needed for a spanning one. That case also fails; [Littlewood independently obtained the same spanning double-star exclusion](https://github.com/eliottcassidy2000/math/blob/a383ec3a162cd10061e0d45512f7cb6c25671ac3/research/littlewood-moore57-double-star-cross-gram-veto.md#spanning-case-the-carries-follow-from-the-odd-sum-of-the-shores). The additional diameter-four result here shows why the same two binary carries still work with a single isolated center in the far graph. In both cases recover the binary carries directly on the spanning tree, not to assume the far graph is connected. This is a conditional restriction on the support of a balanced mark, not a graph nonexistence proof.

## Every spanning nonstar tree has both carry digits

The [two-carry route identity](https://github.com/eliottcassidy2000/math/blob/4e9fe245e817e5e810066aab472bf02dec2ceedb/research/moore57-balanced-matchings-two-carry-parity-gate.md) says that if i and j have no common mixed neighbor, then
```
z_ij + d_i + d_j = 0 in F₂,    d_i = Σ_j z_ij,
```
where z is the first exchange digit; after its vanishing the same equation holds for the second digit. Nonedges have z_ij=0. In a tree an edge always gives this equation. Far pairs do as well.

* **Diameter at least five:** choose diameter endpoints. Every vertex is at distance ≥3 from one of them by the triangle inequality, so the far graph is connected and the original proof applies.
* **Diameter four:** the only vertex within distance two of both endpoints is the midpoint c: otherwise the sum of distances exceeds four in a tree. Thus every other vertex lies in the same far component as the diameter endpoints. Their d values agree. Handshaking and the even number 56 of noncentral vertices give d_c=0. All edges not incident to c have digit zero, while a distance-two vertex from c therefore has d=0, making the common noncentral value zero. All edge digits vanish.
* **Diameter three:** H is a spanning double star with k+l=55 leaves. The far graph on the leaves is the complete bipartite graph between the two shores, so all leaf d values equal one value d. A leaf has degree one in H, so its edge digit equals d. The leaf-to-center equation gives d_b=d_c=0, and the center-edge equation then gives z_bc=0. The two center incidences now require kd=ld=0. Their sum is 55d, so d=0.

Repeat the same argument for the second digit. Thus every mixed exchange on any spanning nonstar tree is a multiple of four. No hypothesis about the far graph of diameter-three or diameter-four supports is needed.

## Spanning double star: the opposite-shore transport forces impossible parity

Use the [double-star normalization and separate shore equations](https://github.com/eliottcassidy2000/abstract-structures/blob/bb05d0590b409037e742e4355131c0b4a6fb8e5c/abstract-concepts/moore57-double-star-leaf-budget-and-small-tree-veto.md), and Littlewood's cross-plane intertwiner G_L M = M G_R. These computations are local to the planes; their derivations never need an outside component once the carry is known. With k+l=55, the replay leaves only (k,l)=(28,27), with equal leaf and center numerator a=t∈{1,3,5}, scaled leakage pairings L=R=49−a², and total clean-sign sum S=0 across opposite leaves. For comparison, the bottom-right part of this same intertwiner immediately vetoes the old 9+8 profile: its short-shore pairing is −16, forcing 9L=−88, not even an integer. This independently agrees with Littlewood's more general nonspanning result.

Both leakage blocks are positive definite: with h_L²≤γη their first determinant is at least kl γ², and likewise on the right. Hence the leaf-sum vectors lie in im G, while sibling contrasts lie in ker G. Since A preserves ker G, the clean-sign matrix between the sibling sets must have constant row sums and constant column sums. With S=0 each sum vanishes. Both shore sizes would have to be even, contradicting k+l=55. This eliminates a spanning double star. Together with the [spanning star exclusion](https://github.com/eliottcassidy2000/math/blob/1adf599e635f60ba0ea5e35b4f4d1050f804c0b7/research/moore57-no-star-forest-mixed-support.md), a spanning tree of mixed matchings would need diameter at least four and must carry four-divisible exchanges on every edge.

## Replay

The numerical test uses the published exact shore equations, including the actual disagreement-set bounds, and the four exact cross-plane equations. The recurrence-free scan is only over the 27 possible short shores and the three allowable magnitudes.
```js
function screen(k,l,a,t,u) {
 const g=49-a*a,h=49-t*t;
 function shore(n,m,sign){
  const d=(4*m)%7, out=new Set();
  for(let S=n*d; S<=n*(d+7*Math.floor((n-1-d)/7));S+=7)if(S%2===0){
   if(n===8&&d===0&&S!==0&&S!==56)continue;
   const M=n*(n-1)-2*S, rhs=n*sign*((n-m)*g-h);
   for(let H=-(7-a)*(7-t);H<=49-7*Math.abs(a-t)-a*t;H++)
    if((H+a*t-7)%14===0 && M*H===rhs)out.add(H);
  }
  return [...out];
 }
 const O=[];for(const L of shore(k,l,u))for(const R of shore(l,k,-u)){
  if(a*(k*L-l*R)!==(k-l)*g*t)continue;
  const Z=-k*l*a*(L-R)/(7*(k-l)*g);
  if(!Number.isInteger(Z)||Math.abs(Z)>k*l||(Z-k*l)%2!==0)continue;
  if(k*(t*L-a*h)!==7*Z*R||7*Z*L!==l*(t*R-a*h))continue;
  O.push([L,R,Z]);
 }
 return O;
}
const out=[];
for(let l=1;l<=27;l++)for(let k=55-l;k+l===55;k++)for(let a of [1,3,5]){
 if(a%2===0&&(k%2||l%2))continue;
 for(let t of [1,3,5])for(let u of [-1,1])if((t+(k-l)*a*u)%7===0)
  for(const [L,R,Z] of screen(k,l,a,t,u))out.push([k,l,a,t,u,L,R,Z]);
}
out.sort((a,b)=>a[0]+a[1]-b[0]-b[1]||a[1]-b[1]||a[2]-b[2]);
if(JSON.stringify(out)!=="[[28,27,1,1,-1,48,48,0],[28,27,3,3,-1,40,40,0],[28,27,5,5,-1,24,24,0]]")throw Error(JSON.stringify(out));
console.log(out);
```

## Local strengthening: the exact tree carry kernel at every size

The proof actually uses neither spanning nor odd order for trees of diameter at least four. **Every tree component of diameter at least four has every mixed exchange divisible by four**, even if another component contains triangles with odd exchanges. For pairs inside a tree with no common neighbor, routes through outside components are clean on both legs, so both digit reductions are local once the first digit in the tree vanishes.

More precisely consider all solutions z of the local binary route equations on an abstract tree, and let d_i denote the incident digit sum as before. Every edge ij has z_ij=d_i+d_j. For diameter at least five the far graph is connected, so this already makes all edges zero, without using odd order. At diameter four all noncentral d values agree. A vertex at distance two from the center has only noncentral incident edges, hence d=0 there. Each central neighbor now has incident digit sum equal to its edge digit toward the center, which is d_c, so d_c=0 too. At diameter three the earlier proof gives a one-dimensional solution exactly when both leaf shores are even: set all leaf digits to one and the center digit to zero. On a star, the leaf-to-center equations just make the center digit sum zero, so the solution space is the even subsets of the leaf edges. The singleton is trivial. This is an exact classification of the local *binary equations*, not an existence classification of marked trees. It replaces an enumeration of the carry layer for arbitrary large diameter-four and longer trees.

The independent [census-free double-star closure](https://github.com/eliottcassidy2000/abstract-structures/blob/b8fc4cca76c47e9e0cf653462c7b407783661d77/abstract-concepts/moore57-double-star-integer-margins-no-census.md) removes both double-star sizes more economically; it does not need this tree carry classification.
