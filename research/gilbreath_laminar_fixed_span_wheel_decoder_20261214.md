# Nested fixed spans have an exact one-rail boundary

Extends [the four-interval wheel chain](https://github.com/eliottcassidy2000/abstract-structures/blob/b1e756f00284332e3f672ea6adfce607aae5b766/cards/marked-ray-escape/gilbreath-wheel-chain-four-interval-state.md) and [its Pareto reduction](https://github.com/eliottcassidy2000/math/blob/004e7ca3ede890dde810b81df697f1ed88a4d374/research/gilbreath_wheel_chain_pareto_and_symbolic_radius_inverse_20261214.md). Fix a wheel modulus W, missed residues for each wheel prime, and a single global assignment of driver signs. Driver j has baseline half-gap d_j and perturbation e_j in [max(-k,1-d_j),k]. At every prefix the baseline offset plus 2 times the cumulative perturbation must avoid the missed residues. Fix an arbitrary laminar family of contiguous spans (nested or disjoint), with an exact total T_v and a permitted interval [A_v,B_v] for the plus-sign perturbation sum in each span. Include the encompassing span with its prescribed total. No sign restriction beyond the one globally shared assignment is needed.

**Theorem.** At fixed radius the entire feasible set of outer plus sums, and a witness for any selected one, are computed by a bottom-up wheel dynamic program polynomial in the number of drivers, number of spans and numerical W, independent of the numerical magnitudes of heights, spans, and radius in arithmetic-operation count. For each possible entrance residue, a fixed span exports its exactly prescribed total T_v and a bank of one-dimensional W-step intervals for the plus sum. No pairing of the two signs needs to be stored at that boundary. This does not claim a magnitude-independent first-radius inversion for nested charts.

## Why gluing needs only one rail

For a parent v, the maximal proper children are disjoint. Write C for the sum of their prescribed totals, D=T_v-C. Choose one attainable interval from each child bank at its actual entry phase. For those choices the sums of the children's plus coordinates fill one W-step interval [l,u]. The children's minus sums are C minus that very same plus sum, not an independent interval. The phase after each child is its entry phase plus T_child (mod W), independently of the chosen child plus sum.

Run along the parent interval in input order. At a direct driver choose a residue and append its rounded interval to the direct plus or minus rail. At a child look up the bank using the current phase, add its plus interval to the child bank sum, and advance by its known exact total. One state has six endpoints: [p,P] and [q,Q] for the direct plus and minus groups, and [l,u] for the aggregate child plus group. Identical six-tuples have identical possible continuations. Inside a fixed six-tuple the three coordinates can vary independently along their rails: each local choice is on a disjoint set of inputs and their phases do not depend on movement by multiples of W.

The parent equation uses **only the direct coordinates**: x+y=D. Check residue compatibility, then the direct plus coordinate lies in [p,P] ∩ [D-Q,D-q]. Reject if empty. Add [l,u], then intersect with the parent quota after rounding its endpoints to the new rail. These operations give the exact parent bank. Backtracking first splits the chosen parent plus sum into the two contributing intervals, then distributes each subtotal among the witnesses for its interval sum. The root tests any requested further margin on its plus coordinate. Different sign assignments at different levels are not covered: the exact identity “child minus = total minus child plus” applies to the shared sign grouping.

## State bound despite huge radii

For comparison calculate unrounded formal endpoints, ignoring phases and not pruning on empty intersections, by the same sum, max, and min arithmetic. At each direct driver a rounded endpoint differs by at most W−1; at a quota the extra rounding differs by at most W−1 as well. Max and min are 1-Lipschitz in the sup norm and sums add errors. Thus at any step all surviving endpoints differ from their corresponding common formal endpoints by at most (r+m)(W−1), where r is the driver count and m the number of marked spans. Formal intervals need not be feasible; only the two numbers are used for comparison. A layer therefore has at most (1+2(r+m)(W−1))^6 six-tuples. Each bank has at most the square of the same range in interval pairs. The number of layers over all shells is O(r+m), there are W possible entry phases, and at most W CRT choices of missed residues when the wheel is a product of distinct primes. Enumerating all of them is still polynomial in numerical W. In the executable replay below only, the last line of the decoder expands the final bank to compare with brute force; the algorithm keeps intervals and does not expand them.

The geometry is a tree of interfaces. A separate local plus/minus optimum on every chart would lose the correlation, while dragging all leaf phases into the parent keeps far too much. The exact total and phase at the child boundary make the unwanted coordinate an affine function of the retained one. The missing case is crossing spans that cannot be split into a tree with prescribed totals, rather than nested overlaps. This is a wheel-admissible wall comparison with one shared sign assignment, not a consecutive-prime realization or a proof of Gilbreath.

## Older atlas transfers

The [marked-reads atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md) supplied three specific moves. Paley-27 addition vs doubling (A10) says to bound the register for the operation itself: the phase exported by sum conservation is fixed even when the internal plus total varies. Kummer pair-of-pants quotients (A05) motivate carrying the deviation from the local overlap constraint instead of separate marginals: the parent cancels exact child totals before intersecting the two direct rails. The Darby two-cone obstruction (A15) makes the marking requirement explicit: a child bank for one sign grouping must not be reused for another just because both agree on the total. The transfer to absolute-shtuka work is a concrete toy test of when overlap cost is actually eliminable, not a mixed-characteristic construction.

Replay: 1,536 small wheel/box comparisons with positive perturbed gaps, signed quotas and nested or sibling spans; 232 have a nonempty joint solution. It compares the full feasible set, not just the optimum.

```js
function solve(d,s,k,W,forbidden,root){
 const n=d.length,mod=x=>((x%W)+W)%W, up=(x,r)=>x+mod(r-x), dn=(x,r)=>x-mod(x-r);
 const h=[0];for(const v of d)h.push(h.at(-1)+2*v);
 const ok=(j,z)=>forbidden.every(([p,m])=>(h[j]+2*z)%p!==m);
 const table=new Map;
 function go(v,z){
  const key=JSON.stringify(v)+":"+z;
  if(table.has(key))return table.get(key);
  const [a,b,T,A,B,ch]=v,kids=new Map(ch.map(c=>[c[0],c]));
  let M=new Map([["0,0,0,0,0,0",[0,0,0,0,0,0]]]),fixed=0;
  for(let j=a;j<b;){
   const c=kids.get(j),Q=new Map;
   for(const f of M.values()){
    const phase=mod(z+fixed+f[0]+f[2]);
    if(c){
     for(const [l,u] of go(c,phase)){
      const g=f.slice();g[4]+=l;g[5]+=u;Q.set(g.join(),g);
     }
    }else{
     for(let r=0;r<W;r++){
      const l=up(Math.max(-k,1-d[j]),r),u=dn(k,r);
      if(l>u||!ok(j+1,mod(phase+r)))continue;
      const g=f.slice(),i=s[j]?0:2;g[i]+=l;g[i+1]+=u;Q.set(g.join(),g);
     }
    }
   }
   M=Q;if(c){fixed+=c[2];j=c[1]}else j++;
  }
  const Z=new Map,D=T-fixed;
  if(ok(a,z)&&ok(b,mod(z+T)))for(const [p,P,q,Q,l,u] of M.values()){
   if(mod(p+q-D))continue;
   const x=Math.max(p,D-Q),y=Math.min(P,D-q);if(x>y)continue;
   const a=Math.max(l+x,up(A,l+x)),b=Math.min(u+y,dn(B,l+x));
   if(a<=b)Z.set([a,b].join(),[a,b]);
  }
  const out=[...Z.values()];table.set(key,out);return out;
 }
 return [...new Set(go(root,0).flatMap(([l,u])=>Array.from({length:1+(u-l)/W},(_,i)=>l+W*i)))].sort((a,b)=>a-b);
}
function brute(d,s,k,W,forbidden,root){
 const n=d.length,mod=x=>((x%W)+W)%W;
 const h=[0];for(const v of d)h.push(h.at(-1)+2*v);
 const ok=(j,z)=>forbidden.every(([p,m])=>(h[j]+2*mod(z))%p!==m);
 const x=[],out=new Set;
 function sum(v){
  const [a,b,T,A,B,ch]=v;let r=0,z=0;
  for(let j=a;j<b;j++){z+=x[j];if(s[j])r+=x[j]}
  if(z!==T||r<A||r>B||ch.some(c=>sum(c)===null))return null;
  return r;
 }
 function go(j,z){
  if(!ok(j,z))return;
  if(j===n){const r=sum(root);if(r!==null)out.add(r);return;}
  for(let e=Math.max(-k,1-d[j]);e<=k;e++){x[j]=e;go(j+1,z+e);}
 }
 go(0,0);return [...out].sort((a,b)=>a-b);
}
let seed=8831;const rand=m=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>4)%m);
let nonempty=0;
for(let i=0;i<1536;i++){
 const n=4+rand(4),k=1+rand(3),W=[3,5,7,15][rand(4)],d=Array.from({length:n},()=>1+rand(8)),s=d.map(()=>rand(2)),f=(W===15?[3,5]:[W]).map(p=>[p,1+rand(p-1)]);
 const a=rand(2),b=n-rand(2),m=(a+b)>>1;
 const x=d.map(v=>Math.max(1-v,rand(2*k+1)-k));
 const mark=(a,b,ch)=>{let T=0,p=0;for(let j=a;j<b;j++){T+=x[j];if(s[j])p+=x[j]}return [a,b,T+(rand(7)===0?1:0),p-rand(4),p+rand(4),ch]};
 const ch=i%3===0?[mark(a,a+1,[]),mark(a+1,b,[])]:[mark(a,b,[mark(m,m+1,[])])];
 const root=mark(0,n,ch);
 const u=solve(d,s,k,W,f,root),v=brute(d,s,k,W,f,root);
 if(u.length)nonempty++;
 if(String(u)!==String(v))throw Error(JSON.stringify({d,s,k,W,f,root,u,v}));
}
console.log({tests:1536,nonempty});
```
