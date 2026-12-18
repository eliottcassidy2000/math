# Minimum shared windows for the certified 24-prime erasure bank

In the [degree-six erasure construction](https://github.com/eliottcassidy2000/math/blob/ef5e21939e88811c7ec6cd4225264f560e082baa/research/weil-prouhet-degree-six-sharp-two-and-three-erasures.md), the 24 individually certified prime orders can be pooled and reassigned. Their incidence with the Gloden 14-mark switch does not change. A block of six distinct primes, with the additional step 1, is usable exactly when all 128 subset sums are distinct. Any pair of blocks with disjoint prime lists has coprime divided jumps in every integer radix; the shared step 1 contributes only the trivial divided factor. Every large switch is compatible with the small switch by the pinned source's exact norm checks. Thus with e erasures, pack e+1 disjoint six-prime blocks. Overlapping positions are allowed, but **not** overlapping prime orders across the large stencils. We assume the fixed Gloden small switch, one step 1 in every large stencil and six of the named 24 prime orders; the result is not an optimum over arbitrary Prouhet switches.

| Erasures | Marks | Prior constructive shared width | Minimum in this 24-prime bank |
|---:|---:|---:|---:|
| 0 | 142 | 348 | 348 |
| 1 | 270 | 634 | 434 |
| 2 | 398 | 894 | 596 |
| 3 | 526 | 1410 | 822 |

Prior widths are the largest spans plus one in the first e+1 rows of the cited four-block construction. All new witnesses are given by the replay below. For three erasures they use, besides step 1 per row:
```
53,107,131,137,179,211
43,79,109,139,223,227
23,31,41,193,263,269
47,59,89,103,241,281
```
The sum of the 24 primes is 3278. When using four disjoint blocks every prime is used, and each shared width is an even integer (two plus the sum of six odd primes). The average bound 3278/4+2 rounds up to 822 and is attained. The largest window need not include a separate stencil block for the Gloden switch, whose span plus one is 103.

For any fixed cap W, the search enumerates all usable six-prime blocks with sum at most W−2. It seeks an unordered collection of disjoint blocks; sorting and visiting only later blocks makes this exhaustive. If r blocks are still needed, at least 6r unused primes are necessary, and the sum of the 6r smallest unused primes must not exceed r(W−2). This pruning is one-sided and exact. The construction and exclusions only concern shared windows and flagged losses of entire switches, not simultaneous writeability or prime-weighted cancellation.

```js
const G=[23,31,41,43,47,53,59,79,89,103,107,109,131,137,139,179,193,211,223,227,241,263,269,281], C=[];
function go(i,S,U,mask,sum){
 if(S.length===7){C.push({S,mask,w:sum+1});return;}
 for(let j=i;j<=G.length-(7-S.length);j++){let l=G[j],V=U.concat(U.map(x=>x+l));if(new Set(V).size===V.length)go(j+1,[...S,l],V,mask|1<<j,sum+l);}
}
go(0,[1],[0,1],0,1);C.sort((a,b)=>a.w-b.w||a.mask-b.mask);
function find(k,W) {
 const E=C.filter(x=>x.w<=W),A=[];
 // Cover mask g bounds any still-unused group by its six smallest free primes.
 function rec(j,m,left){
  if(!left)return true;
  const avail=G.filter((_,i)=>!(m>>i&1));
  if(avail.length<left*6||avail.slice(0,left*6).reduce((a,b)=>a+b,0)>left*(W-2))return false;
  for(;j<E.length;j++){let e=E[j];if(e.mask&m)continue;A.push(e);if(rec(j+1,m|e.mask,left-1))return true;A.pop();}
  return false;
 }
 return rec(0,0,k)?A:null;
}
function opt(k){let lo=0,hi=1400;while(lo+1<hi){let m=(lo+hi)>>1;if(find(k,m))hi=m;else lo=m;}return [hi,find(k,hi)];}

if(C.length!==27722)throw Error("block census");
[348,434,596,822].forEach((expected,i)=>{
 const [W,bank]=opt(i+1);
 if(W!==expected||!bank||find(i+1,W-1))throw Error("width");
 console.log(W,bank.map(e=>e.S));
});
```

## Literal radix gcd: exact slot reuse at these minimum widths

With k=e+1 large stencils and the small one, any two can be left after e losses. For literal jumps (no stripping of powers of b), at most one of the k+1 stencils may start away from zero: otherwise keep two shifted switches at base two and get an even gcd. The condition is also sufficient: at p dividing b, a normalized jump from an anchored stencil is a unit (its constant term is ±1 before and after dividing by (x−1)^7); at every other prime, translation is by a unit. The [general anchor obstruction](https://github.com/eliottcassidy2000/math/blob/f8e724e81c736e66fdaa0f478de5d1efddb76ab1/research/prouhet-literal-gcd-erasure-anchor-congestion.md) explains the distinction from disjoint writable layouts using normalized reports.

There are 1, 4, and 53 unordered prime packings at the respective sharp widths for one, two, and three erased switches. Over every placement that retains the literal gcd, the largest numbers of **distinct used slots** are exactly 217, 316, and 415. Thus the unavoidable excess placements (total marks minus distinct occupied slots) are 53, 82, and 111. At each optimum the maximum occupancy can also be made equal to the forced k: select the first maximizing witness found by the replay. Its full cumulative occupancy profile (numbers used at least 1, 2, … times) is respectively (217,53,0), (316,74,8,0), and (415,90,17,4,0). In the middle case a large stencil shifts by two; optimizing only translations of the small stencil does not enumerate all legal placements.

Append this code to the preceding replay. Each mask stores a trimmed support; the update to each occupancy layer is a union with the intersection of the lower layer and the incoming mask. The only placements needed are zero shifts for all but one stencil and every shift for that stencil within the window.
```js
const small=[0,1,13,18,27,38,44,58,64,75,84,89,101,102];
const bits=A=>A.reduce((m,x)=>m|(1n<<BigInt(x)),0n);
const pc=x=>x.toString(2).split("1").length-1;
function support(S){let U=[0];for(const l of S)U=U.concat(U.map(x=>x+l));return bits(U);}
function lay(k,W){
 const E=C.filter(x=>x.w<=W); E.forEach(e=>e.b??=support(e.S));let A=[], np=0,best=-1,bestTop=[];
 const S0={w:103,b:bits(small),S:[]};
 function evaluate(){
  np++;
  const E=[S0,...A], n=E.length;
  for(let i=0;i<n;i++){
   let union=0n, levels=Array(n+1).fill(0n);
   for(let j=0;j<n;j++)if(i!==j){const m=E[j].b;union|=m;for(let t=n;t>=2;t--)levels[t]|=levels[t-1]&m;levels[1]|=m;}
   for(let d=0;d<=W-E[i].w;d++){
    const m=E[i].b<<BigInt(d),count=pc(union|m);
    if(count<best)continue;
    const hist=levels.map((q,t)=>t?pc(q|(t===1?m:levels[t-1]&m)):W);
    if(count>best){best=count;bestTop=[];}
    if(bestTop.length<10)bestTop.push({shift:i,d,sets:E.map(e=>e.S),hist});
   }
  }
 }
 function rec(j,mask,left){
  if(!left){evaluate();return;}
  const x=G.filter((_,i)=>!(mask>>i&1));
  if(x.length<6*left||x.slice(0,6*left).reduce((s,x)=>s+x,0)>left*(W-2))return;
  for(;j<E.length;j++){let e=E[j];if(mask&e.mask)continue;A.push(e);rec(j+1,mask|e.mask,left-1);A.pop();}
 }
 rec(0,0,k);
 return {np,best,bestTop};
}
[[2,434,1,217],[3,596,4,316],[4,822,53,415]].forEach(([k,W,np,best])=>{
 const h=lay(k,W);
 if(h.np!==np||h.best!==best||h.bestTop[0].hist[k+1]!==0)throw Error("occupancy");
 console.log(h.bestTop[0]);
});
```
