# Exact sparse parity audits on a truncated Gilbreath cone

Let `I` be a nonempty lower ideal of the Boolean lattice, with the relation `j ⊆ i` meaning bit inclusion. An ordinary left-edge audit of a width-N absolute-difference cone has `I={0,...,N−1}` and observes `y_i=(D^i X)_0 mod 2`. Set `x_j=X_j mod 2`. Pascal modulo two gives `y_i=(Zx)_i= XOR_{j⊆i} x_j`. Define `u(j)=#{i in I : j⊆i}`.

**Sparse gate theorem.** Under the promise that at most k input entries are odd, the unique inclusion-minimal fixed bank that decides whether *none* is odd is exactly `{j:u(j)≤k}`. The exact worst-case count is unchanged for adaptive queries. To recover the whole odd-input pattern from a fixed bank, the unique minimal bank instead has `u(j)≤2k`. For an arbitrary bank B, the minimum weight of a nonzero invisible input is exactly `min_{j not in B} u(j)` (infinity if none omitted).

## Proof

Over F₂, Z²=1: the coefficient for j⊆i in Z² is the interval size `2^|i\j|`, which vanishes unless i=j. The unit output at j therefore has inverse equal to the indicator of the upper set of j in I and weighs u(j). This makes every qualifying j mandatory. Against an adaptive zero-gate algorithm, take its query trajectory on the all-zero tape; if it skips any such j, the corresponding inverse unit vector gives exactly the same answers on that trajectory.

For the reverse bound, write any nonzero invisible tape as `x(i)=Σ_{j⊆i} y_j` and choose an inclusion-maximal R in the support of y. For every disjoint S with R∪S in I, look at the disjoint little cube of inputs S∪T with T⊆R. Summing x over it kills every coefficient not containing R (some free bit contributes two equal terms), and y_R survives; no strictly larger coefficient containing R survives by maximality. Lower closure ensures every vertex of the cube belongs to I. There are exactly u(R) such disjoint cubes, each providing at least one odd input. This proves the distance formula. Finally, two distinct k-sparse patterns differ in a nonempty pattern of weight ≤2k, and every such difference can be partitioned into two k-sparse patterns; this proves the fixed-bank recovery claim.

On a full dyadic width 2^r, u(j)=2^(r−popcount(j)). The mandatory top reads are the complements of low-degree monomial checks: in raw bit-coordinate variables the j-th check is the product of (1+x_b) over bits missing from j. This is the familiar Reed–Muller check bank ([Reed 1954](https://doi.org/10.1109/TIT.1954.1057465)); the disjoint-cube proof also handles the genuinely uneven upper-set sizes at truncated width. At width 27 with at most two odd sites, exactly 10 parity rows certify the all-even gate and 14 recover the defect set. No early stopping saves a row in the worst case for the gate. If s adversarial answers may be wrong and e erased, a fixed audit allowing repeats requires and suffices to ask **each mandatory row** 2s+e+1 times: the inverse unit vector changes only replies at that row, so the two adversarial answer balls intersect at any smaller repetition count. This last pricing is for fixed audits, not adaptive noisy audits.

## What transfers to prime cones

The [cap-two last-front card](https://github.com/eliottcassidy2000/abstract-structures/commit/90ad63ed54a83c21fe30e900de4178decedf39a8) requires an all-even cone before its divided Pascal read can yield a 2. The [dyadic forecast proof](https://github.com/eliottcassidy2000/math/commit/b41e23e5f524e286ca9b9f4b5fcbec93c56c6ec8) and [finite memory lower bound](https://github.com/eliottcassidy2000/abstract-structures/commit/28cbf937a93880d4e86cf165e3ef1a29ba878775) concern probabilities; here the query bound is deterministic and the two information prices differ. The [March Hadamard census](https://github.com/eliottcassidy2000/math/commit/d566871f63150f95e69c4493160bbc76ee2cc73d) likewise separates observable low-degree coordinates from interactions, but its tournament observable is not this linear oracle.

For half-gaps between actual odd primes, the raw odd count is exactly the number of switches of the successive primes' mod-4 classes. An apex XOR alone cannot give an upper bound for that count. The prime-side application therefore needs both an independent height cap and an actual sparse-switch certificate on the chosen cone (or chosen deeper row); neither is provided here. In [Odlyzko's paper, §3](https://www-users.cse.umn.edu/~odlyzko/doc/arch/gilbreath.conj.pdf), an observed several-row run in {0,2} was explicitly kept distinct from persistence. These audits certify one modeled cone at a time and do not replace the anchored coverage argument.

## Replay

131,844 banks on 35 test ideals, and 29,523 literal cap-two cones. The min-subset loop computes minimum invisible weight independently for every omission mask.

```js
// Node.js; exact binary Pascal audit and cap-two checks.
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const sub=(a,b)=>(a&b)===a;
const ids=n=>Array.from({length:n},(_,j)=>j);
function replay(I){
  const N=I.length, u=I.map(j=>I.filter(i=>sub(j,i)).length);
  const Z=x=>I.reduce((y,i,t)=>y|(I.reduce((s,j,k)=>s^(sub(j,i)?(x>>k)&1:0),0)<<t),0);
  const Y=ids(1<<N).map(Z);
  for(let x=0;x<Y.length;x++)if(Y[Y[x]]!==x)throw Error("involution");
  const wt=Y.map((v,y)=>v?pop(v):Infinity);
  const d=wt.slice();
  for(let b=0;b<N;b++)for(let a=0;a<d.length;a++)if(a&(1<<b))d[a]=Math.min(d[a],d[a^(1<<b)]);
  for(let a=0;a<d.length;a++){
    const expected=Math.min(Infinity,...u.filter((_,t)=>(a>>t)&1));
    if(d[a]!==expected)throw Error("minimum distance");
  }
  return d.length;
}
let banks=0, ideals=0, cones=0;
for(let n=1;n<=16;n++){banks+=replay(ids(n));ideals++;}
for(let mask=1;mask<256;mask++){
  const I=ids(8).filter(j=>(mask>>j)&1);
  if(I.every(i=>ids(8).every(j=>!sub(j,i)||I.includes(j)))){banks+=replay(I);ideals++;}
}
for(let n=1;n<=9;n++)for(let w=0;w<3**n;w++){
  const x=ids(n).map(i=>Math.floor(w/3**i)%3);let y=x.slice();
  while(y.length>1)y=y.slice(1).map((v,i)=>Math.abs(v-y[i]));
  const expected=x.includes(1)?false:!!x.reduce((s,v,i)=>s^(sub(i,n-1)?v/2:0),0);
  if((y[0]===2)!==expected)throw Error("integer cone");
  cones++;
}
const counts=ids(27).map(j=>ids(27).filter(i=>sub(j,i)).length);
console.log({banks,ideals,cones,width27:[1,2,4].map(k=>counts.filter(u=>u<=k).length)});
```
