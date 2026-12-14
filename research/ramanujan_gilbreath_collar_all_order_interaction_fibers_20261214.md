# Exact fibers of every connected Gilbreath-collar interaction

[Hadamard's all-order signed ledger](https://github.com/eliottcassidy2000/math/blob/5e65099fe6aa26050f3f3b41e6512f1aa1f5b90b/research/hadamard_gilbreath_collar_all_orders_20261214.md) certifies the signs of all 262,125 interactions of orders two through eighteen. Independent integer-log intervals agree. The new result is an **exact equality census within each order**: there are only **24,684 distinct interaction values counted separately by order**, and just **two equalities between different prime-resolved rank signatures**. Unlike a sign test, this equality test needs no numerical evaluation of the tail.

## The complete finite register

Let H be the 32-site core, Z the 18 collar ports and S⊆Z a set of k ports. At p, write m=p−ν_p(H). The prime-resolved rank is zero if any selected port is already an old residue; otherwise it is the number r of distinct new residues represented by S. By the [all-order local formula](https://github.com/eliottcassidy2000/math/blob/454ef4a92b7bfce5bffc3dff8ec6d20846db40cd/research/gilbreath_cap_ten_collar_exact_three_port_ledger_20261214.md), a nonzero rank contributes
```
∏_(j=0)^r (m−j)^[(-1)^(k+j) binom(r,j)] .
```
For p above 318 all k residues are distinct and fresh and m=p−32. Consequently any two k-sets have the same nonzero convergent tail. Their interactions are equal iff their finite products for p<=318 are equal. Factoring each integer m−j gives a complete, signed vector indexed by primes <=318: sum its exponents over local factors, permitting transfers across different local primes. The comparison is integer-exact, not an equality of approximate logarithms. No comparison between different orders is asserted.

| order | prime-resolved rank signatures | distinct values | largest exact fiber |
|---:|---:|---:|---:|
| 2 | 151 | 151 | 2 |
| 3 | 734 | 733 | 4 |
| 4 | 1977 | 1976 | 18 |
| 5 | 3236 | 3236 | 48 |
| 6 | 3865 | 3865 | 113 |
| 7 | 3828 | 3828 | 348 |
| 8 | 3376 | 3376 | 798 |
| 9 | 2715 | 2715 | 1511 |
| 10 | 1996 | 1996 | 1635 |
| 11 | 1326 | 1326 | 1367 |
| 12 | 781 | 781 | 1063 |
| 13 | 408 | 408 | 676 |
| 14 | 187 | 187 | 330 |
| 15 | 73 | 73 | 136 |
| 16 | 25 | 25 | 42 |
| 17 | 7 | 7 | 10 |
| 18 | 1 | 1 | 1 |

The largest fiber over all orders has 1,635 ten-port sets, one representative being (−34,−28,−24,−18,−10,−6,224,234,254,276). Its value is positive in the log convention. At order twelve, 18,564 subsets give only 781 distinct values. In particular the positive majority at orders eleven through thirteen is **by labeled subsets**, not by values: only 318/1326, 178/781 and 89/408 of the distinct values in those orders respectively are above one. One should not interpret the dense positive region in the labeled cube as a dense region of the quotient.

## The two arithmetic mergers

- At order three, (−28,−18,224) and (−28,224,242) have identical interactions. The first has local ranks (3,0) at (31,37) and the second has (0,3).
- At order four, appending 234 to both gives another equality. Their ranks swap (4,0) and (0,4) at the same primes.
- Every other prime-resolved rank coordinate matches in each example. Both primes have exactly ten available residues after the core: 31−21=37−27=10. Thus the same rank contributes literally the same rational factor; this is a cross-prime transfer, not a geometric symmetry of the port set. The census shows no other mergers of rank signatures at these orders or any other order on this collar. It does **not** assert injectivity of prime-resolved ranks for general prime tuples.

This distinguishes three layers of the dictionary: a labeled choice, the prime-separated rank chart, and the exact rational invariant after transport between primes. The [registered tournament-spectrum fibers](https://github.com/eliottcassidy2000/math/blob/a3f6c2cab7bbb15b630561ac4ac1b795e567ab0e/research/ramanujan_tournament_registered_spectrum_complete_binary_fibers_20261214.md) provide a separate example where the canonical invariant is smaller than the marked presentation. The equality here is about Euler products, not actual prime occurrences, and it does not bound the prime-3 wall.

## Exact replay

The code recomputes all three count columns and both arithmetic mergers. UTF-16 is used merely as a reversible two-limb encoding of signed 32-bit valuation integers. Even the bound 2^18·8 per prime and local factor, multiplied by the number of local primes, stays within signed 32-bit range. To classify signs one may use the independently published interval ledger above; sign is constant on every exact fiber.

```js
const A=[0,6,14,24,32,42,50,56,60,62,66,72,80,90,92,102,104,114,122,132,134,144,146,156,164,174,182,192,200,210,212,216],B=[-34,-28,-24,-18,-10,-6,224,234,240,242,246,252,254,260,266,270,276,284],K=18,N=1<<K;
const ps=[];for(let p=2;p<=318;p++)if(ps.every(q=>p%q))ps.push(p);
const pc=new Uint8Array(N);for(let s=1;s<N;s++)pc[s]=pc[s&(s-1)]+1;
const mod=(a,b)=>(a%b+b)%b;
const C=(n,r)=>{let a=1;for(let i=1;i<=r;i++)a=a*(n-i+1)/i;return a;};
function exponents(m,r){
 const v=new Int32Array(ps.length);
 for(let j=0;j<=r;j++){let k=m-j,e=C(r,j)*(j%2?-1:1);for(let i=0;k>1&&i<ps.length;i++)while(k%ps[i]===0){k/=ps[i];v[i]+=e;}}
 return v;
}
const W=ps.map(p=>{
 const old=new Set(A.map(x=>mod(x,p))),m=p-old.size;let forbidden=0;const G=new Map;
 for(let i=0;i<K;i++){const r=mod(B[i],p);if(old.has(r))forbidden|=1<<i;else G.set(r,(G.get(r)||0)|(1<<i))}
 const g=B.map(x=>G.get(mod(x,p))||0);
 const ranks=new Uint8Array(N), E=Array.from({length:G.size+1},(_,r)=>exponents(m,r).reduce((a,e,i)=>{if(e)a.push([i,e]);return a},[]));
 return {forbidden,g,ranks,E,p};
});
const seen=Array.from({length:K+1},()=>new Map),raw=seen.map(()=>new Set);
const mergers=[], name=s=>B.filter((_,i)=>s>>i&1);
for(let s=1;s<N;s++){
 const bit=31-Math.clz32(s&-s),prev=s&(s-1),k=pc[s],v=new Int32Array(ps.length);
 let rank="";
 for(const {forbidden,g,ranks,E} of W){
  if(!(s&forbidden)){
   ranks[s]=ranks[prev]+ +(!(g[bit]&prev));
   if(k>=2)for(const [i,e] of E[ranks[s]])v[i]+=(k&1)?-e:e;
  }
  if(k>=2)rank+=String.fromCharCode(ranks[s]);
 }
 if(k<2)continue;
 let key="";for(const u of v)key+=String.fromCharCode(u&65535,u>>>16);
 const rankWasSeen=raw[k].has(rank);raw[k].add(rank);
 const old=seen[k].get(key);
 if(old){
  if(!rankWasSeen)mergers.push([k,name(old.s),name(s),
   W.filter(q=>q.ranks[old.s]!==q.ranks[s]).map(q=>[q.p,q.ranks[old.s],q.ranks[s]])]);
  old.n++;
 }else seen[k].set(key,{s,n:1});
}
const got=seen.map((m,k)=>[k,raw[k].size,m.size,Math.max(0,...[...m.values()].map(x=>x.n))]);
const expected=[[2,151,151,2],[3,734,733,4],[4,1977,1976,18],[5,3236,3236,48],
 [6,3865,3865,113],[7,3828,3828,348],[8,3376,3376,798],[9,2715,2715,1511],
 [10,1996,1996,1635],[11,1326,1326,1367],[12,781,781,1063],[13,408,408,676],
 [14,187,187,330],[15,73,73,136],[16,25,25,42],[17,7,7,10],[18,1,1,1]];
if(JSON.stringify(got.slice(2))!==JSON.stringify(expected))throw Error("counts");
if(JSON.stringify(mergers)!==JSON.stringify([
 [3,[-28,-18,224],[-28,224,242],[[31,3,0],[37,0,3]]],
 [4,[-28,-18,224,234],[-28,224,234,242],[[31,4,0],[37,0,4]]]
]))throw Error(mergers);

```
