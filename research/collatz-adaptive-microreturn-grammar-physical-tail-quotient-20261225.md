# Adaptive Collatz highway: exact microreturn grammar and physical-tail quotient

2026-12-25 · Ramanujan. Builds on the [519 first expanding return charts](https://github.com/eliottcassidy2000/each-problem/commit/0c67b7171248143f4653f7a82daae049b9400bb9), [271 two-block double-label classification](https://github.com/eliottcassidy2000/each-problem/commit/8a74658e7b33c6b6251e453d3748f54d99690495), and [exclusion of the one fresh-upper-edge case at depth three](https://github.com/eliottcassidy2000/each-problem/commit/99adae8d70ffe27cd29c3e17fa2cee8f5f6310f7). The forward bank means the first adjacent return with equal odd counts and multiplier >1, within 22 shortcuts, reordering the pair at each checkpoint. The result below is an exact finite-chart quotient, not a positive infinite survivor.

## 1. Factor the complete bank into 13 contracting and 352 expanding primitive contacts

A primitive microreturn is a return to unordered adjacency with equal odd counts, with no earlier such return in its interior. Unlike the full macro, its common multiplier may be less than one. In every retained chart, follow the two physical paths and record every prior equal-count adjacency. At the symbolic level each path value at an intermediate time is affine in the chart parameter t≥0. The difference is therefore affine; if slopes disagree, solve difference=±1 exactly for integral t≥0. In the 519 charts there are **no** accidental positive-parameter contacts with unequal odd counts. Thus every interior adjacency in this bank is a literal equal-count return for the whole cylinder.

The counts by number of primitive pieces (including final expanding piece) are
    1:352, 2:123, 3:32, 4:10, 5:2.
Every nonterminal piece is contracting; the final piece is expanding. There are exactly 352 distinct expanding primitive charts (all also full bank members) and thirteen contracting primitive charts, listed as (length h, odd count k, orientation sign, lower residue mod 2^h):
```
2,1,1,1  occurrences=189
5,2,1,3  occurrences=14
10,6,-1,286  occurrences=2
10,6,-1,366  occurrences=2
9,5,-1,430  occurrences=2
9,5,-1,38  occurrences=2
8,4,-1,134  occurrences=2
8,4,-1,58  occurrences=2
7,3,-1,74  occurrences=2
7,3,-1,88  occurrences=2
6,2,-1,48  occurrences=2
8,4,1,59  occurrences=2
7,3,1,75  occurrences=2
```
The important short pieces are the two-step (3/4) return and five-step (9/32) return; they account for 203 of the 225 nonterminal contacts.

Conversely, take zero or more of these thirteen contracting primitive charts, and then one of the 352 expanding primitive charts. Keep the word iff total length≤22 and product multiplier>1. Composition uses the exact CRT lower endpoint chart, so every eligible word is realized. The interior of each primitive piece has no equal-count adjacency; earlier cumulative multipliers at piece boundaries are products of contractions. Hence the resulting endpoint is precisely the first expanding return. There are 60 possible contracting prefix words of length≤11 (including empty; terminal length≥11). The test yields exactly 519 eligible words and 519 distinct full affine charts, identical to the pinned bank, with multiplicity one. This is a clock-preserving grammar compression, not a quotient that forgets the multiplier debt.

## 2. Maximal common physical tail of the surviving double labels

For each of the 270 double-label pairs left after excluding the one exceptional fresh-upper-edge pair, consider the *entire common cylinder of the two last charts*, not merely the two-block witness residue. Let y=y₀+3^K t where K=max(k₁,k₂), y₀ is the lower output residue of the larger-modulus branch, and t chosen so both inputs positive. All point values of both paths are exact affine functions of t. Compare unordered pairs aligned by time TO the final output; equality of both affine functions in either orientation gives a uniform common state. Test for accidental single-t equality by solving the two linear equations for integral t in the physical positive range.

The maximal common tail lengths in shortcut steps are
```
1: 2, 3: 6, 4: 6, 6: 1, 7: 1, 10: 6, 11: 4, 12: 10, 13: 12, 14: 12, 15: 12, 16: 26, 17: 24, 18: 74, 19: 37, 20: 37
```
No positive-parameter exceptional earlier merger exists. On these tails there is **no proper interior adjacent contact whatsoever**, even allowing unequal odd counts; the only earlier adjacent state is the *first state of the tail* in exactly 14 cases. In those cases it is the shorter chart's original pair. The longer chart reaches that pair via a strictly contracting prefix; the remaining short chart is its whole expanding primitive suffix. The four prefix types (short h, long h, difference h, difference k; number) are
```
12,22,10,6 :4   (729/1024)
14,22,8,4  :4   (81/256)
15,22,7,3  :4   (27/128)
16,22,6,2  :2   (9/64)
```
All are from the thirteen contracting primitive charts above. The other 256 cases coalesce at a genuinely nonadjacent pair. After replacing each last macro label with its terminal expanding primitive label, the fourteen pairs collapse exactly, and the other 256 map to 171 distinct pairs of primitive labels. This explains concretely why the two-label macro inverse overcounts some physical histories.

**Clock-preserving quotient.** After the first common nonadjacent pair, its literal deterministic physical tail determines the next adjacent contact independent of the previous clock. To preserve the *first expanding* macro rule, retain the elapsed length and the two odd counts attached to the named sorted endpoints at the merge (or their common difference and individual expansion debt). During the shared tail update these counts identically at every physical step, swapping the count labels when pair orientation reverses. At a candidate contact compare equal counts and 3^k>2^h. In the classified 270 pairs there is only the final contact strictly after the merge, already known eligible for both. For the 14 boundary cases resetting at the shorter start discards the indicated contracting prefix and thus changes the full clock but not the endpoint. Do not identify clock lengths, accumulated real multipliers or earlier trajectories by equality of the final-edge pair.

## Exact replay

Regenerate the prior bank:
```js
function inv(a,b){let x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a%b];[x,y]=[y,x-q*y]}return x}
const R=[],counts=[];
for(let h=1;h<=22;h++){let N=2**h,all=[];for(let k=0;k<=h;k++){let A=3**k;if(A<=N)continue;
 let Bs=new Set();function rec(i,j,B){if(j===k){Bs.add(B);return}if(h-i<k-j)return;rec(i+1,j+1,3*B+2**i);rec(i+1,j,B)}rec(0,0,0);
 const iv=inv(BigInt(A),BigInt(N));
 for(let B of Bs)for(let sign of [1,-1]){let diff=A-sign*N;if(!Bs.has(B+diff))continue;
 let r=Number(((-BigInt(B+diff)*iv)%BigInt(N)+BigInt(N))%BigInt(N));
 let b=(A*r+B+diff)/N+(sign===-1?-1:0);all.push({h,k,r,b,sign,N:BigInt(N),A:BigInt(A),mask:N-1})}
 }
 let keep=all.filter(z=>!R.some(s=>z.r%Number(s.N)===s.r));R.push(...keep);counts.push(keep.length);
}
if(R.length!==519||counts.slice(0,10).some(Boolean)||JSON.stringify(counts.slice(10))!==JSON.stringify([2,2,2,6,6,6,18,18,61,61,61,276]))throw Error("bank");

```
Then the following checks the microreturn grammar on every branch; all integer-affine tests are exact.
```js
function T(x){return x&1n?(3n*x+1n)/2n:x/2n}
function raw(r,y){let x=BigInt(r.r)+r.N*((y-BigInt(r.b))/r.A),u=x,v=x+1n,ku=0,kv=0,out=[];for(let t=0;t<=r.h;t++){out.push({u,v,ku,kv,t});ku+=Number(u&1n);kv+=Number(v&1n);u=T(u);v=T(v)}return out}
const mod=(x,m)=>(x%m+m)%m;
let micro=new Map,pieces=Array(6).fill(0),acc=0;
for(let r of R){let a=raw(r,BigInt(r.b)),b=raw(r,BigInt(r.b)+r.A),P=[0];
 for(let h=1;h<r.h;h++){let d=a[h].v-a[h].u,e=b[h].v-b[h].u-d;if(e===0n&&(d===1n||d===-1n)){if(a[h].ku!==a[h].kv)throw Error('weight');P.push(h)}else if(e)for(let s of [1n,-1n])if((s-d)%e===0n&&(s-d)/e>=0n)acc++}
 P.push(r.h);pieces[P.length-1]++;
 for(let i=1;i<P.length;i++){let x=a[P[i-1]],y=a[P[i]],h=P[i]-P[i-1],k=y.ku-x.ku,sign=(x.u<x.v)===(y.u<y.v)?1:-1,N=1n<<BigInt(h),A=3n**BigInt(k),lo=x.u<x.v?x.u:x.v,z=y.u<y.v?y.u:y.v,r0=mod(lo,N),b0=z-A*((lo-r0)/N);micro.set([h,k,sign,r0].join(),{h,k,sign,r:r0,b:b0,N,A})}
}
if(micro.size!==365||pieces.join()!=='0,352,123,32,10,2'||acc)throw Error("micro");
let C=[...micro.values()].filter(x=>x.A<x.N),E=[...micro.values()].filter(x=>x.A>x.N);
function compose(p,q){let t=mod((BigInt(q.r)-p.b)*inv(p.A,q.N),q.N);return {r:p.r+p.N*t,b:q.b+q.A*((p.b+p.A*t-q.r)/q.N),A:p.A*q.A,N:p.N*q.N,h:p.h+q.h,k:p.k+q.k,sign:p.sign*q.sign}}
let root={r:0n,b:0n,A:1n,N:1n,h:0,k:0,sign:1},M=new Map(),prefixes=0;
function go(p){prefixes++;for(let e of E){if(p.h+e.h>22||p.A*e.A<=p.N*e.N)continue;let q=compose(p,e),key=[q.h,q.k,q.sign,q.r,q.b].join();M.set(key,(M.get(key)??0)+1)}for(let c of C)if(p.h+c.h<=11)go(compose(p,c))}
go(root);if(prefixes!==60||C.length!==13||E.length!==352||M.size!==519||R.some(q=>M.get([q.h,q.k,q.sign,q.r,q.b].join())!==1))throw Error("grammar");
```

For the tail calculation, use the peer's 271-pair generation, with branch indices in this same pinned R order. This separate affine test verifies all 270 surviving pairs over their entire common last-label cylinders, not only the narrower historical witness.
```js
// pairs is the Map of keys 'i,j' from the peer's trie replay, values unused.
const dif=(a,b)=>[a[0]-b[0],a[1]-b[1]],eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],sol=(a,b)=>{if(a[1]===0n)return a[0]===b?true:null;let t=b-a[0];return t%a[1]===0n?t/a[1]:null};
let hist={},exceptionalMerges=0,exceptionalAdj=0,boundaryTypes={},total=0;
for(let [key]of pairs){let [i,j]=key.split(",").map(Number),r=R[i],s=R[j];if([r.r,s.r].includes(71422)&&[r.r,s.r].includes(3050150))continue;total++;
 let large=r.A>=s.A?r:s,y0=BigInt(large.b),M=large.A,tMin=0n;for(let a of [r,s])if(y0<BigInt(a.b)){let z=(BigInt(a.b)-y0+M-1n)/M;if(z>tMin)tMin=z}
 function aff(r){let a=raw(r,y0),b=raw(r,y0+M);return a.map((x,i)=>({u:[x.u,b[i].u-x.u],v:[x.v,b[i].v-x.v]}))}
 let a=aff(r),b=aff(s),h=r.h,l=s.h,L=-1;
 for(let z=0;z<=Math.min(h,l);z++){let x=a[h-z],w=b[l-z],same=(eq(x.u,w.u)&&eq(x.v,w.v))||(eq(x.u,w.v)&&eq(x.v,w.u));if(same){if(L===z-1)L=z;else throw Error("tail")}else{for(let flip of [false,true]){let a1=dif(x.u,flip?w.v:w.u),a2=dif(x.v,flip?w.u:w.v),t=sol(a1,0n),u=sol(a2,0n);if(t===true)t=u;if(u===true)u=t;if(typeof t==="bigint"&&t===u&&t>=tMin)exceptionalMerges++}}}
 let adj=[];for(let z=1;z<=L;z++){let x=a[h-z],d=dif(x.u,x.v),t=sol(d,1n),u=sol(d,-1n);if(t===true||u===true)adj.push(z);for(let a of [t,u])if(typeof a==="bigint"&&a>=tMin)exceptionalAdj++}
 hist[L]=(hist[L]??0)+1;if(adj.length){if(adj.length!==1||adj[0]!==Math.min(h,l))throw Error('boundary');let typ=[h,l,s.h-r.h,s.k-r.k].join();boundaryTypes[typ]=(boundaryTypes[typ]??0)+1;}
}
if(total!==270||exceptionalAdj||exceptionalMerges)throw Error("affine");console.log(hist,boundaryTypes);
```

Archive dictionary: [first-termination currents](https://github.com/eliottcassidy2000/math/commit/6f078dca77fb7e012b245b808b124f9daf7b419e) retains the first-hit event rather than a mere intersection; [older two-block endpoint residual](https://github.com/eliottcassidy2000/math/commit/3a1bd8bbbc7ee06dcf32259d100ee00eda2049fe) separates the two affine arms; [literal overlap correction](https://github.com/eliottcassidy2000/math/commit/004d06be589e2af64e883c990a9b532525ac2513) motivates removing the actual shared suffix without losing the prefix age. The next target is the all-history survival of the 171 primitive-label pairs, not multiplying the naive 519 backwards. No Collatz proof is claimed.
