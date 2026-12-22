# Two-border wild Frobenius signatures: exact automaton and full growth exponent

Extends [the full two-border Frobenius rank and filtration formula](https://github.com/eliottcassidy2000/math/commit/2ab87d2354dedac73164a2c68fa6a61810f68e97) and [Euler's one-border growth law](https://github.com/eliottcassidy2000/math/commit/751fd5baba22d299d1d303e0edf2c794e70f16c2). Set q=p^r. At level s, h=p^s, denote by x,y the first off-h-grid exponents of the two border polynomials (q means absent). A new record at level s must have exact p-adic valuation s−1 and be smaller than its predecessor. Choices at different levels correspond to actual polynomials, by putting a nonzero coefficient at each chosen record.

The filtered signature at this level reads exactly
    u=min(x,y), v=max(x,y) if max(x,y)<q-h, otherwise v=q.
Indeed subtract the baseline grid, then the first extra degree q+u recovers u. Remove the one associated progression through 2q; any remaining progression begins at q+max(x,y)+h and recovers the other record. If this progression does not exist because the other record lies in the last h positions (or is absent), it is invisible. The formula remains valid for equal records and multiplicities, and u=q means no extra degrees.

**Deterministic quotient.** At step s→s+1 the output pair (u,v) suffices to compute all possible next output pairs. When v=q represents a hidden larger record, its actual value is at least q-h. The next visibility cutoff q-ph is smaller. Any newly visible record is below every previous hidden value, hence eligible; any invisible choice that would violate actual descending order leaves the output unchanged. The observed minimum also behaves correctly: a new hidden record larger than the actual hidden value cannot lower the observed minimum, and a record below it is necessarily eligible. Thus replace each hidden larger record by q, take independent possible new records, sort and mask again, deduplicate next states. Different prefixes are distinct signatures; count with this quotient and sum over final states.

For p=2 the exact counts through r=7 are
    2, 6, 38, 702, 33662, 3701351, 963414928.
For p=3 through r=4: 3,28,2067,921371.
For p=5 through r=3: 5,325,594425.
The binary counts through r=5 were also obtained by explicitly enumerating unordered pairs of the one-border record histories and comparing full signature words.

Replay (JS):
```js
function count(p,r){
 let q=p**r,D=new Map([[q*(q+1)+q,1n]]);
 for(let s=1;s<=r;s++){
  let h=p**s,base=h/p,vals=[];
  for(let x=base;x<q;x+=base)if(x%h)vals.push(x);
  let E=new Map();
  for(let [id,num] of D){
   let u=Math.floor(id/(q+1)),v=id%(q+1);
   let U=[u,...vals.filter(x=>x<u)],V=[v,...vals.filter(x=>x<v)],next=new Set();
   for(let x of U)for(let y of V){
    let a=Math.min(x,y),b=Math.max(x,y);
    if(b>=q-h)b=q;
    next.add(a*(q+1)+b);
   }
   for(let k of next)E.set(k,(E.get(k)??0n)+num);
  }
  D=E;
 }
 return [...D.values()].reduce((a,b)=>a+b,0n);
}
```

## Growth exponent doubles, despite the hidden larger record

For fixed p the number is p^(r²+O(r log(r+2))). Upper bound: square the one-border bound (or multiply the independent record choice counts ignoring their descending constraints).

For the lower bound reserve two disjoint groups of decreasing intervals inside [1,q/2], one strictly below the other. Within each group divide its length, a fixed fraction of q, into r successive disjoint intervals of length >=c q/r. At level s choose a record of exact valuation s−1 in the corresponding interval. For s<=r-C log_p(r+2) each interval has at least c' p^(r-s)/r admissible integers, choosing C sufficiently large. Their order strictly decreases, and every recorded value is <q/2<q-p^s at these stages. Both records are therefore read without ambiguity, and the two groups identify which is lower throughout. Stop making new records in the remaining stages. The product of the two choice counts gives logarithm base p at least r²−O(r log(r+2)). This meets the upper scale.

These are counts of actual intrinsic Frobenius filtration signatures, so give lower bounds on unmarked local Artin isomorphism types at the same minimum length q²+2q. They are not asserted to exhaust all abstract isomorphism classes.
