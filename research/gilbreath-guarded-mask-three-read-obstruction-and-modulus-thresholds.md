# The guarded palette has a hard three-read cutoff at nine bits

This extends the [four-bit modulus census](https://github.com/eliottcassidy2000/abstract-structures/blob/25beee2bd7192c4f4ef7923f9ebe991102349871/research/gilbreath-four-mask-modulus-first-three-four-read-threshold.md) in the abstract k-bit address bank. Use addresses 0≤s≤4k−1 and any guard subset S. A read of mask x is the subset product of factors max(1,s+1−4j) at j∈S with x_j=1, reduced modulo q. Repeated observations may have independent faults.

## Exact small thresholds and a modulus-independent obstruction

For one wrong report, three reads require every individual row to distinguish every mask. Conversely any single injective row can be read three times and decoded by majority. For k=2,…,8 the first moduli and one witnessing address are
```
k       2    3    4    5    6    7     8
q       5   13   17   51  157  431  1033
s       7    9   15   19   21   25    30
```
The composite modulus 51 is genuinely optimal at five bits. The five- and six-bit numerical thresholds were also found independently in [Hardy's census](https://github.com/eliottcassidy2000/math/blob/480ed2d82f9bccdc66dc01cdc506def749c4eadc/research/hardy-gilbreath-five-six-mask-modulus-thresholds.md). Four reads first work modulo 11 at five bits and modulo 17 at six bits, with banks
```
k=5: (13,15), (17,21), (17,30), (19,27)
k=6: (13,11), (21,61), (23,54), (23,63)
```
where the second entry is the guard bitmask. Every two-coordinate projection of these banks is injective.

For a single row to be injective all guard bits must be active, and the last factor must exceed one. So only three addresses remain, giving factor sets in increasing order:
```
2,6,10,…,4k−2;   3,7,11,…,4k−1;   4,8,12,…,4k.
```
The last set collides already at k=6 by 4·24=8·12. The first collides by k=8 via 2·30=6·10. The middle collides by k=9 via 3·35=7·15. These are equalities over the integers, so changing the ring cannot help. Therefore for **k≥9 no three-read bank can work at any modulus**. This also rules out three adaptive reads: without an injective first read, two masks share an honest first answer and two remaining reads cannot separate two candidates when one further lie is allowed (answer the second report as one candidate, then the third as the other). If the three rows must instead be distinct as functions on the masks, impossibility already holds for k≥6. For k=2,3,4,5, the first moduli with three distinct injective rows are 13,34,43,113. Distinctness of the three address rows at each of those witness moduli is checked by their different singleton values.

At modulus 2^k there is another general lower certificate. If all retained factors are odd, their products use at most 2^(k−1) residues. If they are even, the k+1 subsets of size at least k−1 all give one of the two residues 0,2^(k−1), for k≥2. Inactive guards and clipped factors have already been excluded.

## Arbitrarily large moduli still cannot keep the number of reads bounded

The integer product of *all* factors in any row divides (4k)!, since the unclipped factors greater than one are distinct integers ≤4k. Hence every read, before or after reduction, has at most τ((4k)!) distinct values. Here
```
log τ((4k)!) = O(k/log k).
```
For primes p≤√(4k), use O(√k log k) by bounding each exponent by 4k. For the remaining primes v_p((4k)!)≤O(k/p); in dyadic bins p≈k/2^j, the elementary prime-counting upper bound gives O(k 2^(−j)/log k) primes, and each log contribution is O(j+1). Summing the bins proves the estimate. If r reads correct one adversarial error then every projection after deleting two coordinates separates all 2^k masks. Thus (r−2) log τ((4k)!)≥k log 2, and **r=Ω(log k)** even with no modulus size restriction. The same order lower bound holds for adaptive trees, whose clean branches each have at most τ((4k)!) children. This is an observer limitation, not something about the distribution of prime masks.

## Exact replay

```js
function row(q,s,S,k){
 const a=Array(1<<k).fill(1);
 for(let x=1;x<a.length;x++){
  const t=x&-x,j=31-Math.clz32(t);
  a[x]=a[x^t]*((S&t)?Math.max(1,s+1-4*j):1)%q;
 }
 return a;
}
function singles(q,k){
 return [4*k-3,4*k-2,4*k-1].filter(s=>new Set(row(q,s,(1<<k)-1,k)).size===1<<k);
}
function four(q,k){
 const R=new Map();
 for(let s=0;s<4*k;s++)for(let S=1;S<1<<k;S++){
  const a=row(q,s,S,k),h=new Map();
  for(const x of a)h.set(x,(h.get(x)??0)+1);
  if(h.size>1&&Math.max(...h.values())<=q&&!R.has(a.join()))R.set(a.join(),{a,s,S});
 }
 const V=[...R.values()], E=V.map(()=>new Set());
 for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++)
  if(new Set(V[i].a.map((x,t)=>q*x+V[j].a[t])).size===1<<k)E[i].add(j);
 for(let i=0;i<V.length;i++)for(const j of E[i])for(const k of E[j])if(E[i].has(k))
  for(const l of E[k])if(E[i].has(l)&&E[j].has(l))return [i,j,k,l].map(t=>[V[t].s,V[t].S]);
}
```
Before filtering a nonconstant row by maximum fiber size, note that any partner offers at most q symbols, so a larger fiber cannot occur in a valid four-bank. A constant row or identical repeated row would itself violate the two-coordinate test at those small moduli, because q<2^k. The clique scan therefore includes every relevant guarded and zero-valued case. For three-read lower checks scan every q from 2^k+1 up to the reported witness and the three active addresses. No prime-occurrence claim follows.
