# First-hit rejoin with an exact terminal prime: sharp mod 32 at depth eight

Consider strictly increasing prime-valued tapes of length 11 starting at 2, with the *same exact final prime*. The reference wall is 1 at depths 1–10. A rival stays 1 through depth 7, first differs at depth 8, and at depth 9 rejoins the reference's **entire** two-cell row. The two tapes need not consist of consecutive primes.

The sharp residue precision at which such a pair can still alias is **mod 32** on the entire triangle; **mod 64** rules out all such pairs. Exactly two pairs attain mod 32:
```
reference: 2 3 5 7 11 19 31 43  67 107 p
rival:     2 3 5 7 11 19 31 43 131 139 p
p = 149: depth-nine row (1,0) in both
p = 151: depth-nine row (1,2) in both
```
At depth eight, both pairs have height 1 versus 65. The entire *wall* comparison word also agrees in these witnesses, but interior comparisons are not required to agree. The smaller unmarked pair already occurs at terminal 37, with height 1 versus 3 and the common row (1,0).

This strengthens the fixed-seed [moving-endpoint triplet rejoin](https://github.com/eliottcassidy2000/math/blob/8e1bbd23e72df11defb53d13f0581d8ebe3973bf/research/gilbreath-anchored-three-prime-tail-first-hit-and-exact-row-rejoin.md) in a different direction, by pinning the exact terminal prime rather than only its residue. It is not the same problem as [reading the depth-eight endpoint](https://github.com/eliottcassidy2000/math/blob/fd2d45f6b9b759686e4c3c499c0b6dc42587ab3a/research/ramanujan-gilbreath-depth-eight-sharp-bit-audit-and-mod-eight-lift.md): here the exact endpoint belongs to depth ten and the failure address is earlier. Unlike the [interior prime-block witnesses](https://github.com/eliottcassidy2000/math/blob/4b3d6e3df6782221339089a872abd2cc8453dd5b/research/gilbreath-dyadic-first-hit-and-rejoin-consecutive-prime-witnesses.md), our seed is the prime 2 but the listed tapes omit primes.

## Why the search is finite without a chosen height cap

Appending x to a prefix with known right edge c transforms x by consecutive maps `y ↦ |y−c_j|`. From a desired new height 1, invert each map by taking c_j ± y whenever nonnegative. Test the recovered source values for strict increase and primality. Iterating generates **all** references, not just those under a height bound; it gives 12,419 references through depth ten, with largest terminal prime 571. The rival shares a terminal prime from that pool. Its first seven confirmed unit heights give just 28 possible prefixes. Its depth-eight source is a prime larger than the prefix and below its terminal. Exclude height one now, invert the depth-nine return exactly, then append the fixed terminal and check full row equality. This is the [right-edge inverse archive](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fold-right-edge-preimages-and-addressed-bit-audits.md) with a first-exit check before the return. The [terminal-reset interval test](https://github.com/eliottcassidy2000/math/blob/86af65ed470e68d5c3633e74d04f8a54315475a8/research/gilbreath-anchored-terminal-reset-interval-and-single-marked-eight-bit-test.md) instead keeps the entire true prefix fixed; these rivals change two carefully addressed sites, so the single-terminal argument does not transfer.

| Required agreement | Pairs | Smallest terminal |
|---|---:|---:|
| No residue check (or mod 2) | 1,908,934 | 37 |
| Mod 4 | 95,111 | 47 |
| Mod 8 | 121 | 61 |
| Mod 16 | 6 | 97 |
| Mod 32 | 2 | 149 |
| Mod 64 | 0 | — |

The final rejoin does not move the first-hit address. A sound glued record still retains the earlier index where the even lateral driver first exceeds 2. On the real consecutive-prime wall this is the missing integer bound, not a residue identity.

## Replay (JS)

```js
const D=a=>{let R=[];for(let b=a;b.length;b=b.slice(1).map((x,j)=>Math.abs(x-b[j])))R.push(b);return R;};
function prime(n){if(n<2)return false;for(let x=2;x*x<=n;x++)if(n%x===0)return false;return true;}
function next(a){
 let s=new Set([1]);
 for(const x of D(a).map(r=>r.at(-1)).reverse()){
  const q=new Set;for(const y of s){q.add(x+y);if(x>=y)q.add(x-y);}s=q;
 }return [...s].filter(p=>p>a.at(-1)&&prime(p));
}
const U=[[[2]]];
for(let n=1;n<=10;n++)U.push(U.at(-1).flatMap(a=>next(a).map(x=>a.concat(x))));
const end=[...new Set(U[10].map(a=>a.at(-1)))].sort((a,b)=>a-b);
if(U[7].length!==28||U[10].length!==12419||end.at(-1)!==571)throw Error("inverse census");
const code=(S,k)=>S.flat().map(x=>x%(2**k)).join(",");
const M=Array.from({length:7},()=>new Map());
for(const a of U[10]){
 const p=a.at(-1),S=D(a),r=S[9].join();
 for(let k=0;k<=6;k++){
  const K=[p,r,code(S,k)].join("/"),A=M[k].get(K)??[];
  A.push(a);M[k].set(K,A);
 }
}
const count=Array(7).fill(0),mins=Array(7).fill(Infinity),top=[];
for(const pre of U[7])for(let q=pre.at(-1)+2;q<end.at(-1);q+=2)if(prime(q)){
 const t=pre.concat(q),h=D(t).at(-1)[0];if(h===1)continue;
 for(const c of next(t))for(const p of end)if(c<p){
  const b=t.concat(c,p),S=D(b),r=S[9].join();
  for(let k=0;k<=6;k++){
   const A=M[k].get([p,r,code(S,k)].join("/"));if(!A)break;
   count[k]+=A.length;mins[k]=Math.min(mins[k],p);
   if(k===5)for(const a of A)top.push([p,a[8],a[9],q,c,h,r]);
  }
 }
}
if(String(count)!=="1908934,1908934,95111,121,6,2,0"||
   String(mins)!=="37,37,47,61,97,149,Infinity"||
   JSON.stringify(top.sort((a,b)=>a[0]-b[0]))!=='[[149,67,107,131,139,65,"1,0"],[151,67,107,131,139,65,"1,2"]]')throw Error("rejoin census");
```
