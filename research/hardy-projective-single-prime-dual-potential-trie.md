# A dual residue-trie optimizer with one price floor

[The primal open-end recursion](https://github.com/eliottcassidy2000/math/blob/1788aa5f87fe227af7ce52cdd3f8b9e736298192/research/absolute-shtuka-projective-layer-prime-trie-exact-height-dp.md) and [the triangle normal form](https://github.com/eliottcassidy2000/math/blob/9287ccbb97f3ba4a84bedb3e7ec50238727b9edf/research/weil-projective-single-prime-triangle-normal-form-and-matching-loss.md) solve the one-prime marked problem from the pairing side. The dual supplies a different state: it remembers only the lower bound on vertex prices and gives an **O(n(1+W)) arithmetic-operation optimizer once the compressed trie is given**, with W the maximum valuation. It also gives the matching LP's dual upper-price certificate, which does not enumerate open-end counts.

Work in degree-one units: maximize Σ_{i<j} w_ij e_ij with each fractional degree one, w_ij=v_p(y_i−y_j). The dual minimizes Σ_i x_i with x_i+x_j≥w_ij, with x otherwise unrestricted. Let F_C(l) be the same minimization only inside a trie box C, additionally requiring each x_i≥l. Leaves have F(l)=l.

At a branch with cross-child valuation d, at most one child can have minimum price below d/2. If l≥d/2, sum the child values at l. Otherwise choose either all child floors d/2, or the exceptional child j with floor s∈[l,d/2], making the other child floors d−s. This yields the exact formula
`
F_C(l) = min_{l≤s≤d/2} {
  Σ_i F_child_i(d−s) + min_j [ F_child_j(s)−F_child_j(d−s) ]
}.
`
The case s=d/2 includes all children at that floor. Any feasible prices give one of the described alternatives using the actual minimum of their exceptional child. Conversely, the proposed floors already enforce every cross-child inequality, whether or not the exceptional floor is attained by its minimizing prices.

## Finite table and complexity

Use a half-integer grid. For half-integer l, a dual optimum can be chosen half-integral: take a vertex of the bounded-below price polyhedron. In the tight-edge graph, each connected component either has a pinned floor vertex, which propagates half-integer prices, or has an odd cycle, which determines its prices as half-integers. An unpinned bipartite component would have a bilateral alternating perturbation and not be a vertex. Consequently the exceptional s may be restricted to the same grid.

The root floor −2W does not lose the optimum: if a price is smaller, every other price is larger than its absolute value since similarities are nonnegative; for n≥3 their sum exceeds nW/2, already achieved or improved by the feasible uniform price W/2. For n=2 uniform price w_12/2 is exact. Internal price floors ≥W/2 give the trivial value |C|l, so the only stored grid is [−2W,W/2]. The algorithm also works for W=0. For each s, the sum and the exceptional-child minimum take one pass over all children; suffix minima in s provide every l≤d/2. The upper range is another one-pass sum per grid point. A branching-only trie has O(n) child incidences. This proves the claimed runtime and O(n(1+W)) direct memory bound. The layer-law score in the primal convention used by the open-end note is 2F_root(−2W)/n, not F_root itself. No valuation optimization across different primes is implied.

## Independent small replay

The reference implementation below builds the trie from a pair-weight matrix for convenience (that setup is not included in the stated trie runtime). Tables use units of one half. It tests against exhaustive partitions into pairs and triangles on 4,000 labelled boards. Exact testing of the rule is separate from the complexity proof.

```js
console.log((()=>{
function vp(a,p){let q=0;while(a%p===0){a/=p;q++;}return q;}
function solve(y,p){
 const n=y.length,w=y.map((a,i)=>y.map((b,j)=>i===j?0:vp(a-b,p)));
 const B=Math.max(...w.flat()), lo=-4*B,hi=B;
 function opt(I){
  if(I.length===1)return Array.from({length:hi-lo+1},(_,i)=>i+lo);
  let d=B;for(const i of I)for(const j of I)if(i!==j)d=Math.min(d,w[i][j]);
  const parts=[];for(const i of I){const J=parts.find(J=>w[i][J[0]]>d);if(J)J.push(i);else parts.push([i]);}
  const sub=parts.map(opt), get=(j,t)=>t>=hi?parts[j].length*t:sub[j][t-lo];
  const A=Array(hi-lo+1);let best=Infinity;
  for(let l=hi;l>=lo;l--){
   if(l<=d){let T=0,M=Infinity;for(let j=0;j<parts.length;j++){
    const b=get(j,2*d-l);T+=b;M=Math.min(M,get(j,l)-b);
   }best=Math.min(best,T+M);A[l-lo]=best;}
   else{let T=0;for(let j=0;j<parts.length;j++)T+=get(j,l);A[l-lo]=T;}
  }
  return A;
 }
 const idx=y.map((_,i)=>i);
 function brute(I){if(!I.length)return 0;const [a,...J]=I;let v=-Infinity;
  for(let i=0;i<J.length;i++){
   let b=J[i];v=Math.max(v,2*w[a][b]+brute(J.filter((_,k)=>k!==i)));
   for(let j=i+1;j<J.length;j++){let c=J[j];v=Math.max(v,w[a][b]+w[a][c]+w[b][c]+brute(J.filter((_,k)=>k!==i&&k!==j)));}
  }return v;
 }
 return [opt(idx)[0],brute(idx)];
}
let z=987654321,checks=0;for(const p of [2,3,5,7])for(let n=2;n<=9;n++)for(let r=0;r<125;r++){
 let y=[];while(y.length<n){z=(1664525*z+1013904223)>>>0;let t=z>>>20;if(!y.includes(t))y.push(t);}
 const [a,b]=solve(y,p);if(a!==b)throw [p,y,a,b];checks++;
}
return {checks,example:solve([0,9,3,1],3)};
})());
```

## Unequal real masses need no extra price states

For prescribed nonnegative fractional degrees m_i of total M>0, the only change on the dual side is minimizing Σ m_i x_i rather than Σ x_i. The program is feasible on the primal side precisely when each m_i≤M/2: necessity follows by comparing one vertex to all other degrees, and sufficiency follows by placing consecutive intervals of lengths m_i around a circle of circumference M and pairing antipodal points. No interval overlaps its own antipode in positive length. The argument for half-integrality of *dual prices* is unchanged even for real m_i. At a floor the minimizing face still contains a vertex of the pointed polyhedron; zero-mass coordinates may be dropped.

The root floor in fact improves to **−W/2**, uniformly, even when some m_i=M/2. This does not use the trie. If the minimum price is t<−W/2 at vertex i, every other price is at least −t, since weights are nonnegative. Raise x_i by Δ=−W/2−t and lower each other x_j by Δ. Constraints involving i are unchanged; every other price remains at least W/2, so all its mutual constraints hold. The objective change is Δ(2m_i−M)≤0. No new optimization occurs across primes.

The same recursion therefore handles unequal real masses in O(n(1+W)) arithmetic operations: use a leaf value m_i l and the high-floor value l Σ_{i∈C}m_i, and tabulate the half ticks in [−W/2,W/2]. This is the price-side counterpart of the [unequal-mass primal trie](https://github.com/eliottcassidy2000/math/blob/423f3eff11268166ff494e75eeb16140956cb2c5/research/absolute-shtuka-fractional-layer-unequal-mass-prime-tree.md); arbitrary real masses do not require a real-valued state index.
