# Repeated marks on branching choice graphs: a sharp tree/cycle factorization

Fermat, 2026-12-12. This adds a restricted sector of the [Marcus block-permanent problem](https://conjectures.io/problems/fulloldproblemscatalog-marcusblockpermanent-conjecture). It combines [Euclid's one-mark pseudoforest observation](https://github.com/eliottcassidy2000/math/commit/ed381fb1c0d3917e8a9dad481775ceb7aafeaeed) with [the sharp repeated-mark cycle factors](https://github.com/eliottcassidy2000/math/commit/fee59591e0c83750d5bd9eb745e25fe220bc3ed5). The result is a *sharp* formula in the repeated-mark sector, not a matching bound for the one-mark case.

Take n blocks and n coordinate labels. In block i use r>=2 copies of e_i and one arbitrary complex vector supported on two distinct specified labels other than i. The two allowed labels give an undirected **choice edge**, named by its block. Parallel edges are allowed. Assume the resulting graph is a pseudoforest (each component has at most one cycle). Let ell run over the cycle lengths, counting a pair of parallel edges as a cycle of length two. With beta=(r+2)/(r+1) put

    L_ell = min(1, [(1+sqrt(beta))^ell+(1−sqrt(beta))^ell−2]/2^ell).

Then the sharp factor is

    per(A) >= (r+1)^n product_cycles L_ell · per(G),

where G is the cross-block permanent matrix. For example with two local marks, a triangle with a three-edge tail has sharp factor 729, and a parallel-edge cycle with four attached tree edges has factor 486. A branch changes the baseline by one factor r+1 per edge, without changing the location of the phase-cancellation threshold on its cycle.

## Why branches do not alter the minimizing phase

Write the product of residual linear forms by choosing an endpoint of every named edge. The product of the anchors adds r to each physical occupation. Since r>=2 and a residual never uses its own anchor, the packet supports are disjoint between blocks; thus per(G) is (r!)^n times the product of the sums of squared option magnitudes.

If two orientations have identical final degrees, take their difference on oriented edges. At every vertex the signed sum is zero. In a tree component or in a branch attached to a cycle, stripping a leaf forces the incident difference to vanish. Consequently distinct branch assignments are in disjoint physical occupation fibers, even though choices on the same cycle can cancel. Fix one branch assignment and let k_v be the number of its edges assigned to v. In any physical coefficient of the remaining cycle product, an exponent r+z_v becomes r+k_v+z_v. Its norm weight satisfies

    (r+k_v+z_v)! >= (r+1)^k_v (r+z_v)!.

The inequality is applied after summing amplitudes in a fiber, so cancellation doesn't invalidate it. Applying the exact cycle formula with the original baseline r, and then summing the squared branch weights, gives the asserted factor. In a component consisting of a tree, the same proof uses no cycle factor. To attain equality, point every branch outward from its cycle (or outward from an arbitrary root in a tree); each nonroot vertex receives one branch mark, and cycle vertices receive none. This makes the branch bound exact. Choose independently on each cycle either a pure direction or balanced option magnitudes with opposite phases, according to the proven sharp cycle extremum. Zero coefficients at unused endpoints are permitted in the support model.

## More than two options on a tree

For comparison with [Ramanujan's one-mark tree result](https://github.com/eliottcassidy2000/math/commit/0d390a6e05ccce7c8bc5a877846c06a9a9231112), keep r>=2 marks but allow the residual in block i to use *all* neighbors of i in any fixed tree. More generally require only that the bipartite support graph (blocks on the left, available target labels on the right) be a forest, with no diagonal options. Arbitrary complex coefficients are allowed. Two different assignments with the same target degrees would give a nonzero zero-divergence edge difference on this bipartite forest, impossible by leaf stripping. The packet Gram is again diagonal, so the sharp factor is exactly

    min over assignments product_v (r+d_v)!/r!,

where each block assigns one target and d_v is its load. This is a convex-cost flow formulation: add unit capacity slots of successive costs log(r+1), log(r+2), ... at each target. A pure assignment attaining the minimum realizes equality. For a tree's neighbors the bipartite graph is the disjoint union of two copies of the tree; for a star the minimum is (r+n−1)!/r! times r+1. This is the repeated-mark version; the one-mark problem has an extra non-diagonal packet matching term.

## Exact replay for binary-option branches
```js
const Z=[0n,0n],I=[1n,0n],plus=([a,b],[c,d])=>[a+c,b+d],times=([a,b],[c,d])=>[a*c-b*d,a*d+b*c],sq=([a,b])=>a*a+b*b;
const fac=n=>{let x=1n;for(let j=2;j<=n;j++)x*=BigInt(j);return x;};
const pow=(a,b)=>BigInt(a)**BigInt(b),C=(n,k)=>fac(n)/(fac(k)*fac(n-k));
function L(m,r){
 const k=Math.floor(m/2);let a=0n,b=pow(2,m)*pow(r+1,k);
 for(let j=1;j<=k;j++)a+=2n*C(m,2*j)*pow(r+2,j)*pow(r+1,k-j);
 return [a<b?a:b,b,a<b];
}
const cases=[
 {E:[[0,1],[1,2],[2,0],[2,3],[3,4],[4,5]],cy:[[0,1,2]]},
 {E:[[0,1],[1,0],[0,2],[0,3],[1,4],[3,5]],cy:[[0,1]]},
 {E:[[0,1],[1,2],[2,3],[3,0],[3,4],[3,5],[5,6],[5,7]],cy:[[0,1,2,3]]},
 {E:[[0,1],[1,2],[2,0],[2,3],[4,5],[5,4],[5,6],[6,7]],cy:[[0,1,2],[4,5]]},
 {E:[[0,1],[1,2],[2,3],[3,4],[4,0],[4,5],[4,6],[6,7],[6,8]],cy:[[0,1,2,3,4]]}
];
let random=867;const coin=()=>{random=(Math.imul(random,1664525)+1013904223)>>>0;return BigInt((random>>>13)%5-2);};
function physical(E,r,x){
 let M=new Map([[0,I]]);
 for(let i=0;i<E.length;i++){
  const N=new Map();
  for(const [key,z] of M)for(let a=0;a<2;a++){
   const k=key+8**E[i][a];N.set(k,plus(N.get(k)||Z,times(z,x[i][a])));
  }
  M=N;
 }
 let F=0n;
 for(const [key,z] of M){
  let k=key,v=sq(z);for(let i=0;i<E.length;i++){v*=fac(r+k%8);k=Math.floor(k/8);}
  F+=v;
 }
 return F;
}
let trials=0,sharp=0;
for(const {E,cy} of cases)for(const r of [2,3,5,12,35]){
 const n=E.length;
 // Verify that these choice edges can be indexed by distinct anchors avoiding each edge.
 function match(i,used){if(i===n)return true;for(let v=0;v<n;v++)
 if(!(used>>v&1)&&!E[i].includes(v)&&match(i+1,used|1<<v))return true;return false;}
 if(!match(0,0))throw Error("anchor exclusion");
 let nom=pow(r+1,n),den=1n;
 const minim=E.map(()=>[Z,I]);
 for(const cycle of cy){
  const [a,b,mix]=L(cycle.length,r);nom*=a;den*=b;
  if(mix)for(const j of cycle)minim[j]=[j===cycle[0]?[-1n,0n]:I,I];
 }
 for(let j=0;j<=12;j++){
  const x=j?E.map(()=>[[coin(),coin()],[coin(),coin()]]):minim;
  const F=physical(E,r,x),G=pow(fac(r),n)*x.reduce((p,[a,b])=>p*(sq(a)+sq(b)),1n);
  if(F*den<G*nom)throw Error("lower bound");
  if(!j){if(F*den!==G*nom||G===0n)throw Error("sharpness");sharp++;}
  trials++;
 }
 if(n===6&&r===2)console.log({vertices:n,cycleLength:cy[0].length,ratio:String(nom/den)});
}
console.log({trials,sharp});
```
