# Six adaptive arc reads: exact full-Hamilton variance by component compression

## Theorem

For a uniform labelled n-tournament write Z=H/(n!/2^(n-1))−1 and V_q=maximum Var(E[Z|q adaptive distinct arc reads]). Put a=2/[n(n−1)], d=(n−2)(n−3), e=(n−4)(n−5). For every n≥8,
[
 V_6(n)=a^2(1500+904/d+1164/d^2)/64.
]
At n=7 replace the three numerators by 1496,976,1396; at n=6 by 1424,768,1216. In particular six reads still do not benefit from a degree-six term in the maximizing tree; this does NOT mean every six-read transcript has zero degree-six term.

This extends [the five-read exact polynomial](https://github.com/eliottcassidy2000/each-problem/commit/ade832e73ddd486c09407e85d79e4b4105beb293). The key reduction is to the **isomorphism type of the oriented revealed graph**, not its insertion order or score sequence. Only 337 nonterminal types are needed at n≥10, versus enumerating millions of histories.

## Proof and certificate

The normalized Walsh coefficient of a revealed nonempty edge set vanishes unless it is a vertex-disjoint union of paths, all with even edge length: collapse each path to a block in the random permutation, and pair its two orientations. If there are l edges and c paths, its signed coefficient is 2^c/(n)_l, with (n)_l the falling factorial. Let W be the signed two-edge sum, J the signed four-edge sum with component weight 2^(c−1), and K the analogous six-edge sum. At any leaf the posterior is a(W+J/d+K/(de)). W equals q−half the sum of squared revealed out-minus-in scores. Each coefficient is determined by the revealed oriented graph alone; deterministic adaptive transcripts condition only on the revealed signs, and unrevealed signs remain independent.

Store the sum of squared leaf numerators as a vector (W²,2WJ,J²,2WK,2JK,K²), summed over all 2^q leaves. Its value at n is the dot product with ((de)²,de²,e²,de,e,1), where de² means d times e squared. At each query choose the largest sum of the two child vectors' evaluated values. Multiply root by a²/(64 d²e²).

Canonically split each partial graph into nonisolated connected components. Within each component sort by (outdegree,indegree) and minimize the binary adjacency word over permutations within the tied classes. Sort component words (including their sizes). This is a complete isomorphism invariant: an isomorphism preserves classes; conversely equal minimum words give a labelled isomorphism. The terminal number of fresh vertices is determined by n and the component sizes; any query of two fresh vertices is a single action type. The code stores only nonterminal states, so no component has more than six vertices and no binary word exceeds 36 bits.

For n≥12 the action space is identical. At n0=12, expand each selected-minus-alternative value as a polynomial in T=n−12, using d=(n0−2)(n0−3)+(2n0−5)T+T² and similarly e. All nine coefficients are nonnegative at every visited type, so the maximizer persists on the entire ray, by backward induction. This is a stronger certificate than comparing numerical values at several large n. For n=6 through 11 solve directly. Integer arithmetic remains exact in JS number here (coefficients and evaluations at these finite n are below 2^53).

Replay results:

| n | root numerator tuple | distinct nonterminal types | leaf calls |
|---|---|---:|---:|
|6|1424,768,1216,0,0,0|262|3660|
|7|1496,976,1396,0,0,0|318|6800|
|8|1500,904,1164,0,0,0|333|8404|
|9|same|336|8920|
|10|same|337|9082|
|11|same|337|9108|
|12|same|337|9110|

At n≥8 the last coordinate is zero; since it is a sum of K², each leaf of the selected optimum has K=0. There are valid queried forests with K≠0 (e.g. a six-edge directed path), so this is a property of the optimal tree, not an identity of H.

## Self-contained replay
```js
function solve(n,q){
const D=(n-2)*(n-3),E=(n-4)*(n-5), ar=[],cache=new Map(),seen=Array(q+1).fill(0),fails=Array(q+1).fill(0),S=new Int32Array(n);
const val=p=>p[0]*D*D*E*E+p[1]*D*E*E+p[2]*E*E+p[3]*D*E+p[4]*E+p[5];
const mul=(a,b)=>{let c=Array(a.length+b.length-1).fill(0);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]+=x*y));return c};
const d=[D,2*n-5,1],e=[E,2*n-9,1],de=mul(d,e),basis=[mul(de,de),mul(de,e),mul(e,e),de,e,[1]];
function pc(x){let c=0;while(x){x&=x-1;c++}return c}
function keyOf(v){
let out=Array(v).fill(0),ins=Array(v).fill(0);for(let [a,b] of ar){out[a]|=1<<b;ins[b]|=1<<a}
let used=0,parts=[];
for(let s=0;s<v;s++)if(!(used>>s&1)){let C=[s];used|=1<<s;for(let i=0;i<C.length;i++)for(let t=0;t<v;t++)if(!(used>>t&1)&&((out[C[i]]|ins[C[i]])>>t&1)){C.push(t);used|=1<<t}
let groups={};for(let x of C){let k=pc(out[x])*16+pc(ins[x]);(groups[k]??=[]).push(x)}
let gs=Object.values(groups),order=[],best=Infinity;
function go(g){if(g===gs.length){let r=0;for(let x of order)for(let y of order)r=r*2+(out[x]>>y&1);best=Math.min(best,r);return}
let L=gs[g];function perm(mask){if(mask===(1<<L.length)-1){go(g+1);return}for(let i=0;i<L.length;i++)if(!(mask>>i&1)){order.push(L[i]);perm(mask|(1<<i));order.pop()}}perm(0)}
go(0);parts.push(C.length+":"+best)}
return parts.sort().join("/")
}
const even=(mask)=>{let adj=Array.from({length:n},()=>[]),num=0;for(let i=0;i<ar.length;i++)if(mask>>i&1){let [a,b]=ar[i];if(adj[a].length===2||adj[b].length===2)return 0;adj[a].push([b,1]);adj[b].push([a,-1]);num++}
let seen=0,sgn=1,c=0,tot=0;for(let i=0;i<n;i++)if(adj[i].length===1&&!(seen>>i&1)){let x=i,prev=-1,l=0;c++;while(true){seen|=1<<x;let a=adj[x].find(([j])=>j!==prev);if(!a)break;sgn*=a[1];l++;prev=x;x=a[0]}if(l%2)return 0;tot+=l}return tot===num?sgn*(1<<(c-1)):0};
function leaf(){let w=ar.length-S.reduce((x,y)=>x+y*y,0)/2,j=0,h=0;for(let m=1;m<1<<ar.length;m++)if(pc(m)===4)j+=even(m);else if(pc(m)===6)h+=even(m);return [w*w,2*w*j,j*j,2*w*h,2*j*h,h*h]}
function F(k,v){seen[k]++;if(!k)return leaf();let key=keyOf(v),old=cache.get(key);if(old)return old;let best=null,opts=[];
for(let i=0;i<=v&&i<n;i++)for(let j=i+1;j<=v+1&&j<n;j++){if(j===v+1&&i!==v)continue;if(ar.some(([a,b])=>(a===i&&b===j)||(a===j&&b===i)))continue;
ar.push([i,j]);S[i]++;S[j]--;let a=F(k-1,Math.max(v,j+1));ar.pop();ar.push([j,i]);S[i]-=2;S[j]+=2;let b=F(k-1,Math.max(v,j+1));S[i]++;S[j]--;ar.pop();
let p=a.map((x,i)=>x+b[i]);opts.push(p);if(!best||val(p)>val(best))best=p;}
for(let p of opts){let diff=best.map((x,i)=>x-p[i]);let poly=Array(9).fill(0);basis.forEach((b,i)=>b.forEach((x,j)=>poly[j]+=diff[i]*x));if(poly.some(x=>x<0))fails[k]++}
cache.set(key,best);return best}
let p=F(q,0);return {n,q,p,seen,fails,cache:cache.size}
}
for(let n=6;n<=12;n++){
 let r=solve(n,6); console.log(r);
 let want=n===6?[1424,768,1216,0,0,0]:n===7?[1496,976,1396,0,0,0]:[1500,904,1164,0,0,0];
 if(String(r.p)!==String(want))throw Error("root mismatch");
 if(n===12&&(r.fails.some(Boolean)||r.cache!==337))throw Error("ray certificate failed");
}
```

## Archive synthesis

[Three adaptive arc reads](https://github.com/eliottcassidy2000/math/blob/2c6b1b7f7b17012c186071c2da60fa86473a89e9/research/random_tournament_hamilton_paths_three_adaptive_arc_reads_20261213.md), [growing wedge budget](https://github.com/eliottcassidy2000/math/blob/2c6b1b7f7b17012c186071c2da60fa86473a89e9/research/adaptive_wedge_query_sharp_asymptotic_20261213/README.md), [repeated-fiber observer](https://github.com/eliottcassidy2000/math/commit/c19c801b1e17d666cdd598db46659fb55af3199b). As with the Collatz affine inverse-involution compression, quotient by an intertwining of the actual action and outcome sets, not by a scalar summary. A fixed-budget stabilization theorem in general follows from finitely many policies up to relabeling and rational posterior coefficients, but the stabilization threshold and optimal policy remain to be found. 
