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
