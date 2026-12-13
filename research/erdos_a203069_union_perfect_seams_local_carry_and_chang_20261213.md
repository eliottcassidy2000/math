# A203069: even the union of perfect seams captures few greedy steps

This concerns the arithmetic overlay, not the settled 224-repair minimum for the 64-row additive board. Let q=2^n and label the XOR coordinates by x=label−1. Call an odd XOR difference d **perfect** if all q/2 distinct unordered pairs x↔x XOR d have an odd composite label sum. A perfect parity-crossing subspace only uses such odd differences. Relax to **all** perfect odd differences at once, without requiring any subspace.

**Results.** For every ε>0, the whole relaxed union captures O_ε(q^(7/12+ε)) actual greedy steps of [A203069](https://oeis.org/A203069). This is also true of opposite-parity successive pairs in the order restricted to labels ≤q. In fact the two captured edge sets are **identical at every dyadic width q≥64**. An exact replay through q=2^22 finds at most 15 captured edges at any tested width; this is a finite observation, not a constant-bound theorem.

## 1. Use the actual modulus, a power of two

The pair-label sum is d+2+2(x AND NOT d). For M=2^(h+1), where h is the highest set bit of d, put all the free low bits of x equal to zero. In width q≥M this gives the entire arithmetic progression
```
d+2 + 2M j,      0 ≤ j ≤ q/M−1.
```
Its initial term is strictly between 0 and 2M and is odd, so there is no concern about accidentally choosing a prime before the first term. If M≤q/2, the last term is at least q. The earlier [least-prime bound for reach](https://github.com/eliottcassidy2000/math/commit/d9809576d2cb3624184602b77f817bd2a3e3ec4f) treated 2M as a general modulus. For a power of two, [Chang, Short character sums for composite moduli, Corollary 11](https://arxiv.org/pdf/1201.0299#page=39) gives a prime in every reduced class below (2M)^(12/5+o(1)). The hypothesis holds since the largest prime factor is constantly 2. In particular, for any fixed η>0, a constant times M^(12/5+η) suffices, uniformly in the residue. Thus perfect odd d must satisfy d≳_η q^(1/(12/5+η)), since M/2≤d<M. This also improves the lower exponent for positional reach, using |x−(x XOR d)|=d at x=0 and the bounded displacement to change it by at most 16.

Take a power-of-two block width H comparable to but below this least possible perfect difference. Any captured edge must cross an H-block boundary. A203069's full jumps have length at most 11, and each vertex belongs to at most two path edges, so each boundary is crossed by O(1) eligible edges. Counting all boundaries gives O(q/H). This excludes the low differences **before** choosing a subspace, hence applies to the entire relaxed union (and any collection of perfect subspaces). Let η be sufficiently small in terms of ε. Compare the [previous fixed-kernel estimate](https://github.com/eliottcassidy2000/math/commit/8596c6b3314f4483339e847cdcc84b52a293aef3), based on exponent 5.2.

## 2. Projection can create no extra captured edge at q≥64

Take the proved displacement bound |a_i−i|≤8 used in the [finite and asymptotic comparison](https://github.com/eliottcassidy2000/math/commit/8596c6b3314f4483339e847cdcc84b52a293aef3). If u,v are consecutive after restricting to labels ≤q, but not consecutive in the full order, there is a deleted label immediately after u. Its full position is at least q−7, so u had position at least q−8 and label at least q−16. The later retained label v satisfies the same lower bound. Both index labels u−1,v−1 therefore lie in the last aligned 32-block of a dyadic q≥32; their XOR is <32.

Every odd d<32 has a prime witness at width 64 (and hence every larger width). In order d=1,3,…,31, a witness x can be chosen as
```
0, 0, 0, 16, 0, 0, 2, 0, 0, 4, 0, 8, 2, 0, 0, 32.
```
For d=31 the prime is 97, so width 64 in this local obstruction cannot be replaced by 32. The other end of the correspondence is automatic: a full step whose labels both survive projection remains consecutive. Thus the edge identity holds for every perfect subspace separately and for their relaxed union, at every dyadic q≥64.

## 3. Only six carry templates per level for actual steps

For two distinct sorted zero-based labels i<j, let h be the leading XOR level. They straddle the midpoint of their common aligned 2^(h+1)-block. Write them locally as 2^h−a and 2^h+b with a≥1, b≥0. Then
```
i XOR j = 2^(h+1)−1−e,   e=(a−1) XOR b ≤ j−i−1.
```
For odd XOR this e is even. The 11 bound on full jumps leaves only e=0,2,4,6,8,10 (low levels may allow fewer). The direct replay separately checks the numerical-gap bound 17 on retained opposite-parity edges. In fact the proof in §2 lets us compute only full edges for q≥64 and avoid using any restricted-jump bound in the theorem.

For each such h,e, the full cube of possible pair sums is a union of progressions
```
d+2+2b + 2^(h+2) j,   b a bit-submask of e,   0≤j<q/2^(h+1).
```
All these branches must be prime-free. This is an exact extraction of the low carry sidecar from the binary staircase address, not a density approximation. It explains why a census of all perfect short-step *types* is cheap even when a census of perfect subspaces is not.

## 4. Exact replay

The relaxed union, not the best rank-three subspace, captures this many full steps, equal to the restricted count:
```
n      6  7  8  9  10  11  12  13  14  15  16  17  18  19  20  21  22
count  2  3  5  3   5  10  11   6   5   5   3   2   4   9  10  15   5
```
At width 512 the relaxed upper bound is 3, versus the known rank-three maximum 2. At width 16,384 the relaxed upper bound is 5; the rank-four optimization is a different read from the [rank-four perfect-seam existence and bandwidth census](https://github.com/eliottcassidy2000/math/commit/20b9483509f7f8b5885380e2a4ac7c7ecc29739e). The relaxation rules out rescuing a positive path density by increasing rank or taking more perfect masks. It says nothing against the occurrence of many legal but non-greedy edges.

```js
function replay(maxN=22){
 const max=2**maxN, cap=2*max+128,pr=new Uint8Array(cap).fill(1);
 pr[0]=pr[1]=0;for(let p=2;p*p<cap;p++)if(pr[p])for(let j=p*p;j<cap;j+=p)pr[j]=0;
 const used=new Uint8Array(max+128), hist=new Int32Array(max), filtered=new Int32Array(max), rows=[];
 let y=1,last=1,position=1,labels=1;used[1]=1;const ptr=[2,3];
 function score(q,L,hh) {
   let edges=0,types=0;const detail=[];
   for(let h=0;h<L;h++)for(let e=0;e<=16&&e<2**h;e+=2){
    const M=2**(h+1),d=M-1-e;
    if(!hh[d])continue;
    let a=e,perfect=true;
    while(true){
     const base=d+2+2*a;
     for(let j=base;j<=base+2*(q-M);j+=2*M)if(pr[j]){perfect=false;break;}
     if(!a||!perfect)break;a=(a-1)&e;
    }
    if(perfect){edges+=hh[d];types++;detail.push([d,hh[d]]);}
   }
   return {edges,types,detail};
 }
 for(let n=6;n<=maxN;n++){
   const q=2**n;
   // Edges with one endpoint >q may appear well before both q-1 and q.
   // Maintain two distinct histograms by target prefix; replay full path afresh
   // for each width so previously seen larger labels are not forgotten.
   used.fill(0,0,q+128);hist.fill(0,0,q);filtered.fill(0,0,q);
   y=last=labels=1;used[1]=1;ptr[0]=2;ptr[1]=3;
   while(labels<q){
    const t=1-(y&1);
    while(used[ptr[t]])ptr[t]+=2;
    let v=ptr[t];
    while(used[v]||pr[v+y])v+=2;
    if(v>=q+128||Math.abs(v-y)>11)throw Error("frontier");
    used[v]=1;
    if(v<=q){
      const d=(v-1)^(last-1);
      if((v^last)&1){if(Math.abs(v-last)>17)throw Error("restricted");filtered[d]++;}
      if(y<=q)hist[(v-1)^(y-1)]++;
      labels++;last=v;
    }
    y=v;
   }
   rows.push({q,full:score(q,n,hist),restricted:score(q,n,filtered)});
 }
 return rows;
}
for(const {q,full,restricted} of replay()){
  if(JSON.stringify(full)!==JSON.stringify(restricted))throw Error("projection");
  console.log(q,full.edges,full.types);
}
```
