# Exact tube interpolation: one gap bit and a linear-height trie sweep

The [exact rational-tube integer program](https://github.com/eliottcassidy2000/absolute-shtuka/blob/dbd774261d2ea942db2f90d49175b090d5dbfffc/sources/project04-clustered-rational-tubes-exact-trie-integer-program.md) compresses further. Let H be the largest demanded valuation, and let L be the number of nodes plus marks in the explicit residue trie. The minimum polynomial degree (or impossibility) and a realizing stratum ledger can be computed in **O(L(H+1)) arithmetic operations**. No table indexed by the degree, no integer-program solver, and no stored list of exact multiplicities is needed. The bound is pseudopolynomial in the height, not a bit-complexity bound polynomial in log H.

## State at a cut

Stop a mark at its required tube depth, keeping children wherever another mark continues. At a node v of depth r, h is the common valuation accumulated *through* depth r: cap the distance to every root at r. Outside the node the distances are already constant across its descendants. Inside the node we optimize only the increments beyond r. Require h=H_i for every mark ending at v; larger-depth marks can only increase it. The root starts at h=0.

For fixed h, the possible local degrees (number of roots in the closed node) have the form

    empty, or {m} ∪ optionally {m+1} ∪ {m+2,m+3,…}.

Indeed any solution can be padded by any n≥2 roots whose distances to every still-marked center in the node are exactly r. If there is an unoccupied child use a linear factor; otherwise use a scaled monic irreducible of degree n over the residue field, as in the exact ledger. Such padding consumes no further valuation. At a node with an unused child, m+1 is always available. At a fully occupied node it is the *only* possible gap and is a necessary bit: over residue F₂, take depth-two centers 0 and 2, both demanding height 1. In their depth-one node at h=1 the minimum local degree is zero, one is impossible, and two works. With only the center 0 the minimum is still zero but one works. The full first instance has minimum degree two (T²+2 is a witness), the second has degree one (T−2).

## One edge, exactly

Let the child state have incoming height k≥h and degree set encoded by minimum m(k) and bit B(k). Write δ=k−h. If n roots reach its closed node, they give exactly n additional valuation. If j roots stop in the open edge, their total fractional increment is an integer s with 0<s<j, unless j=0 and s=0. Thus n+s=δ and the edge costs n+j. Ignoring infeasible child states:

- If δ<m(k), no realization exists.
- If δ=m(k), the sole possible degree at this k is δ.
- If δ>m(k), the degrees at this k contain every integer at least δ+1: choose n=m(k), s=δ−n, and any j≥s+1. The degree δ is also possible exactly when the child can realize δ (so the only missing case is δ=m(k)+1 and the bit is false).

This uses the realizations in the exact ledger, including its binomial open-edge factors. It does not assume integral root distances.

## Linear scan and reconstruction

Let k₀(h) be the least k with k−m(k)≥h, treating infeasible m as infinity. As h rises, k₀ is nondecreasing, so one forward pointer finds all k₀ in O(H+1) per edge. At a fixed h, the edge minimum is at most k₀−h+1 and no contribution from k can cost less than k−h. Thus only k₀,k₀+1,k₀+2 can affect either the minimum or its successor. The edge stores those two answers (minimum and bit). The edge union itself need not be a full tail: the *node* has the guaranteed tail, by padding with roots that stop at that node. The parent only uses the minimum and successor of each edge, so no stronger statement about edge tails is required or used.

At a node the minimum is the sum of the edge minima. Its successor is possible iff either an edge has its own successor or there is an unused child for one exiting root. This follows because every summand is at least its own minimum. All remaining exact degree values at the node follow by the padding lemma. Terminal nodes allow every nonnegative degree if their h matches the ending marks. Retaining the winning k and the relevant recipe backtracks a root ledger; the cited exact program then produces explicit monic factors. With one polynomial this applies directly, and also supplies the separate scalar budgets in [the common-pivot Smith construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4f9fba7872d0756d5ee4d05e02fdc6eb73332410/sources/project04-exact-clustered-smith-padding-over-fraction-field.md). It does not assert scalar degree bounds when the minimizing minor changes across tubes.

## Integer replay

The second implementation expands the actual allowed strata and compares minimum degrees through degree five, including tests of impossible or larger targets. There are 25,536 comparisons over three residue field sizes. The recurrence above, not that finite check, supplies the general complexity and correctness.

```js
const V=(p,a,b)=>{if(a===b)return 99;let d=Math.abs(a-b),r=0;while(d%p===0){d/=p;r++}return r};
function build(p,A){
 const R={a:0,r:0,req:[],kids:new Map};for(let j=0;j<A.length;j++){let [a,t,h]=A[j],v=R;for(let r=1,s=1;r<=t;r++,s*=p){const k=Math.floor(a/s)%p;if(!v.kids.has(k))v.kids.set(k,{a,r,req:[],kids:new Map});v=v.kids.get(k)}v.req.push(h)}
 return R;
}
function opt(p,A){
 const R=build(p,A),H=Math.max(0,...A.map(x=>x[2])),INF=Infinity;
 function pass(C) {
  let k0=0;const E=[];
  for(let h=0;h<=H;h++){
   while(k0<=H&&k0-C[k0][0]<h)k0++;
   let m=INF,plus=false;
   const r=[];
   for(let k=k0;k<=Math.min(H,k0+2);k++){
    const d=k-h,[b,e]=C[k];if(d<b)continue;
    const singleton=d===b, lo=d===b+1&&!e?d+1:d;
    r.push([lo,!singleton]);m=Math.min(m,lo);
   }
   if(m<INF)plus=r.some(([k,tail])=>tail?k<=m+1:k===m+1);
   E.push([m,plus]);
  }
  return E;
 }
 function fill(v){
  const kids=[...v.kids.values()].map(u=>pass(fill(u))), table=[];
  for(let h=0;h<=H;h++){
   if(v.req.some(z=>z!==h)||kids.some(C=>C[h][0]===INF)){table[h]=[INF,false];continue}
   let m=0,plus=v.kids.size<p;
   for(const C of kids){m+=C[h][0];if(C[h][1])plus=true;}
   table[h]=[m,plus];
  }
  return table;
 }
 return fill(R)[0][0];
}
function brute(p,A,D){
 const R=build(p,A), leaves=[];
 function walk(v){const root=(i,n,s,edge)=>A.map(([a,t])=>{
   const r=v.r,k=V(p,a,v.a);if(!edge)return Math.min(r,k,t)*n;
   return k>=r&&t>=r?(r-1)*n+s:Math.min(k,r-1,t)*n;
 });
 const X=[[0,A.map(()=>0)]];
 if(v.r)for(let n=1;n<=D;n++)if(n!==1||v.kids.size<p)X.push([n,root(0,n,0,false)]);
 if(X.length>1)leaves.push(X);
 if(v.r){const Y=[[0,A.map(()=>0)]];for(let n=2;n<=D;n++)for(let s=1;s<n;s++)Y.push([n,root(0,n,s,true)]);leaves.push(Y)}
 for(const u of v.kids.values())walk(u);
 }
 walk(R);
 let dp=new Map([[A.map(()=>0).join(),0]]);
 for(const L of leaves){const nd=new Map;for(const [word,d] of dp){const h=word.split(',').map(Number);for(const [n,g] of L)if(d+n<=D){const k=h.map((u,i)=>u+g[i]).join();nd.set(k,Math.min(nd.get(k)??Infinity,d+n))}}dp=nd}
 return dp;
}
let check=0,seed=31;function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n;}
for(const p of [2,3,5])for(let k=0;k<35;k++){
 const A=Array.from({length:1+rnd(5)},()=>[rnd(p**3),1+rnd(3),0]), B=brute(p,A,5);
 for(const [hs,d] of B){const h=hs.split(',').map(Number), T=A.map(([a,t],i)=>[a,t,h[i]]);
  if(opt(p,T)!==d)throw Error(JSON.stringify({p,T,d,got:opt(p,T)}));check++;}
 for(let j=0;j<15;j++){const T=A.map(([a,t])=>[a,t,rnd(7)]), d=opt(p,T), e=B.get(T.map(x=>x[2]).join());
  if((d<=5?d:undefined)!==e)throw Error('negative screen');check++;}
}
if(opt(2,[[0,2,1],[2,2,1]])!==2||opt(2,[[0,2,1]])!==1)throw Error('one-hole fixture');
console.log(check);
```
