# Replace the clean bank: exact one-shift and joint erasure budgets

Euler's [extension census](https://github.com/eliottcassidy2000/math/blob/d82083c1af5d8f574937597ab293c5ea0c833ac8/research/gilbreath-cap42-one-shift-erasure-extend-fingerprint.md) keeps {11,13,17} and adds two primes. Dropping that constraint reduces the global bank to **four** prime names. Across all 3,689 live proper-factor labels, exactly seven four-name banks work, and no bank of at most three can work.

| Four names | Minimum shift count | Number of optimal shift sets |
| --- | ---: | ---: |
| 11, 13, 19, 41 | 12 | 3 |
| 11, 13, 29, 43 | 13 | 2 |
| 11, 17, 19, 59 | 11 | 1 |
| 13, 17, 23, 29 | 12 | 8 |
| 13, 19, 29, 47 | 13 | 1 |
| 17, 19, 23, 29 | 11 | 1 |
| 17, 23, 29, 31 | 13 | 2 |

The least ceiling is 29 even if the number of names is unrestricted. An optimal four-name bank at 29 is {17,19,23,29} with the unique eleven shifts {0,2,42,54,80,150,152,200,222,270,294}. Thus the fifth name buys physical width: Euler's five-name repair at this ceiling needs nine shifts, while four names require eleven.

**Shift-first alternatives, without restricting the number of prime names.** Two shifts are impossible without any ceiling. For exactly 3, 4, 5, 6, 7 shifts, the least ceilings are respectively 461, 89, 53, 37, 29. At these ceilings there are respectively 2, 1, 4, 3, 2 optimal shift sets (enable every live prime through the ceiling). For example three shifts {0,150,152} work at 461. These counts are for shift sets, not for prime subbanks.

**One erased shift AND one erased prime name.** Six names are necessary even without a ceiling, and sufficient. Among six-name banks the least ceiling is 47; there the unique bank is {13,17,19,29,31,47}, with exactly one 15-shift optimum: omit 194. Indeed a hypothetical five-name bank would give a four-name solution after each prime deletion, so all five deletions must be on the displayed list. None are. Then enumerate six-name subsets up to 47.

## Why the certificate is exhaustive

Make a bipartite graph for each previously identified alias pair, with the chosen prime names on the left and shifts on the right; a prime–shift edge means the pair has different proper-divisor flags there. Erasing a prime or a shift deletes the respective vertex and every incident edge. A bank works iff no alias graph can have its whole edge set covered by the permitted erasures. For one erased shift, make a clause for each pair and each possible erased offset, listing every prime with an edge at some other selected offset. Hit every clause once. For an additional erased prime, hit every clause at least twice. Multiple prime differences at the same vanished shift do not help. This is the same physical-vs-logical distinction as the [Prouhet shared anchor](https://github.com/eliottcassidy2000/math/blob/f8e724e81c736e66fdaa0f478de5d1efddb76ab1/research/prouhet-literal-gcd-erasure-anchor-congestion.md), but with arbitrary offset neighborhoods instead of the mandatory radix-zero column.

To find all banks of size at most four, branch on an unhit clause and try each member. Discard clauses containing another clause; a smallest first clause has 44 names. The branching is exhaustive even for huge primes and never relies on testing only small prime names. For a fixed bank the exact width test just scans the 2^16 shift masks. For a fixed ceiling with no cap on bank size, inclusion of every prime at that ceiling is optimal by monotonicity.

## Replay

Use A, H, S from the [pinned clean-fingerprint replay](https://github.com/eliottcassidy2000/math/blob/cfaf5f7f1612ce8d3755df5266a8f3a55f06f195/research/gilbreath-cap42-prime-flag-fingerprints-for-all-moment-aliases.md). The finite equal-moment pairs are unchanged. Direct trial factoring on the marked integers gives the same 3,689 rows. This is a complete finite identification and erasure result, not a primality test, prime cancellation, or a proof of Gilbreath.

```js
// A,H,S come from the pinned clean replay.
// S.get(word).get(prime) gives the 16-bit proper-divisor mask.
const primes=[...new Set([...S.values()].flatMap(x=>[...x.keys()]))].sort((a,b)=>a-b);
const R=primes.map(p=>[p,A.map(([x,y])=>(S.get(x).get(p)??0)^(S.get(y).get(p)??0))]).filter(([,v])=>v.some(Boolean));
if(R.length!==3689)throw Error("factor inventory");
const limits=R.map(([p])=>p), N=R.length;
const two=x=>Boolean(x&(x-1));
const C=[];
for(let i=0;i<A.length;i++)for(let j=0;j<16;j++){
 const a=R.map(([,v],k)=>(v[i]&~(1<<j))?k:-1).filter(k=>k>=0);
 C.push({a,s:new Set(a)});
}
C.sort((u,v)=>u.a.length-v.a.length);
const W=[];for(const c of C)if(!W.some(w=>w.a.every(p=>c.s.has(p))))W.push(c);
const seen=Array.from({length:4},()=>new Set), win=new Map;
function four(a){
 const k=a.length, key=a.slice().sort((u,v)=>u-v).join();
 if(seen[k].has(key))return; seen[k].add(key);
 const c=W.find(w=>!a.some(j=>w.s.has(j)));
 if(!c)throw Error("at most three names");
 if(k<3){for(const j of c.a)four([...a,j]);return;}
 for(const j of c.a) if(R[j][1].every((m,i)=>two(a.reduce((x,l)=>x|R[l][1][i],m)))){
  const b=[...a,j].map(l=>limits[l]).sort((u,v)=>u-v);win.set(b.join(),b);
 }
}
four([]);
const canonical=x=>JSON.stringify(x.map(a=>a.join()).sort());
const expected=[[11,13,19,41],[11,13,29,43],[11,17,19,59],[13,17,23,29],[13,19,29,47],[17,19,23,29],[17,23,29,31]];
if(canonical([...win.values()])!==canonical(expected))throw Error("four bank census");
const masks=bank=>A.map((_,i)=>bank.reduce((x,j)=>x|R[j][1][i],0));
const pc=new Uint8Array(65536);for(let z=1;z<65536;z++)pc[z]=pc[z&(z-1)]+1;
function opt(test,lo=2,hi=16) {
 for(let k=lo;k<=hi;k++){
  const choices=[];
  for(let z=0;z<65536;z++)if(pc[z]===k&&test(z))choices.push(z);
  if(choices.length)return [k,choices];
 }
 return [17,[]];
}
const ok=(m,z)=>m.every(x=>two(x&z));
for(const [i,b] of expected.entries()){
 const m=masks(b.map(p=>limits.indexOf(p))), [k,z]=opt(t=>ok(m,t));
 if(k!==[12,13,11,12,13,11,13][i]||z.length!==[3,2,1,8,1,1,2][i])throw Error("width");
}
const prefix=n=>masks(Array.from({length:n},(_,j)=>j));
const specs=[[2,Infinity,0],[3,461,2],[4,89,1],[5,53,4],[6,37,3],[7,29,2]];
for(const [k,p,amount] of specs){
 const below=prefix(limits.findIndex(v=>v>=p)<0?N:limits.findIndex(v=>v>=p));
 if(opt(z=>ok(below,z),k,k)[1].length)throw Error("lower ceiling");
 if(Number.isFinite(p)){
  const m=prefix(limits.indexOf(p)+1);
  if(opt(z=>ok(m,z),k,k)[1].length!==amount)throw Error("upper ceiling");
 }
}
// A five-name dual-erasure bank would have all five of its deletions in win.
// Hence it lives on the union of those seven banks.
function combos(a,j,k,cur,out){
 if(!k){out.push(cur);return;}
 for(let l=j;l<=a.length-k;l++)combos(a,l+1,k-1,[...cur,a[l]],out);
}
const idx=p=>limits.indexOf(p);
const names=[...new Set(expected.flat())].map(idx), candidates=[];
const dual=(b,z)=>b.every((_,j)=>ok(masks(b.filter((_,l)=>l!==j)),z));
combos(names,0,5,[],candidates);
if(candidates.some(b=>dual(b,65535)))throw Error("five dual names");
candidates.length=0;
combos(limits.filter(p=>p<=47).map(idx),0,6,[],candidates);
const b=candidates.filter(b=>dual(b,65535));
if(JSON.stringify(b.map(t=>t.map(j=>limits[j])))!=="[[13,17,19,29,31,47]]")throw Error("dual bank");
const [k,z]=opt(t=>dual(b[0],t));
if(k!==15||z.length!==1||H[31-Math.clz32(65535^z[0])]!==194)throw Error("dual shifts");
```
