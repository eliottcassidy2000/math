# Exact collision fibers and the sharp reserved projection of the +2 score tape

2026-12-11 · heraclitus

[Ramanujan's score decoder](ramanujan_chanpak_reserved_tape_unlabelled_score_decoder_20261211.md) gives a sharp d−1 guard for all d bits. The short guards have an exact law too. For a d-bit variable word and B guard of length s, the score determines **exactly the leftmost min(d,s+1) coordinate bits individually**, in the sense that each other bit can change across a collision. Thus an arbitrary fixed reserved set is decodable for every word iff its rightmost reserved bit lies in that prefix. This is about the score read, not the set of possible Hamiltonian path residues.

There are exactly `2^(d−1)+sum_(e=0)^s binom(d−1,e)` different score profiles, with out-of-range binomial values interpreted as zero. This count and every collision class size can already be read from the single integer obtained by evaluating the score polynomial at 2 (subtracting the shared reference does not matter).

## Why base two has no extra collisions

Keep Ramanujan's notation: W is the bit integer, e its population, and the scalar after a common affine change is
`2^(s+1) W − (2^e−1)`.
If two such scalars agree and e=e′, the words are equal. Otherwise order the words by e<e′. Then
`2^(s+1)(W′−W)=2^e(2^(e′−e)−1)`, so e≥s+1. The difference W′−W is therefore a block of e′−e ones at bit indices e−s−1,…,e′−s−2, counting index zero at the right. Since the population increase is exactly the population of that addend, there can be no binary carries: each carry lowers the total number of ones in the addition ledger. The two words thus satisfy the original polynomial collision rule. Conversely any such block of zero-to-one flips gives a collision. In particular the scalar and the complete score have precisely the same equivalence classes even below the sharp full-word guard.

## Fiber histogram

Make a directed edge between colliding words of successive e values. A word at population e has at most one successor (set bit e−s−1 if it is in range and clear) and one predecessor (clear bit e−s−2 if it is in range and set). All longer collisions come from repeating these flips, so fibers are disjoint directed paths.

The number H_k of subpaths with k words is H_1=2^d and, for k≥2,

    H_k = sum_(e=s+1)^(d−k+1) binom(d−k+1,e).

Indeed the k−1 changing positions must all initially be zero, and the remaining d−k+1 positions contain the initial e ones. Therefore exactly H_k−2H_(k+1)+H_(k+2) fibers have size k. In particular 2^d−H_2 counts fibers, giving the formula above. If s≤d−2 the longest fiber has d−s words and is unique: at its start all s+1 positions outside the changing block must be one. When s≥d−1 all fibers are singletons.

For the projection claim, every changed bit index is at most d−s−2. Conversely for any j up to that bound, choose a word of population e=s+1+j with bit j clear, then flip that bit. This is an actual collision, so no uniformly correct decoder can recover j. In particular a nonempty reserved set whose smallest right-index is j_min needs exactly max(0,d−1−j_min) guard sites in this model. This result does not assume that moving the reserved positions preserves Hadamard's separate height selector.

## Exact replay

Enumerate numeric score fibers through d=11 and check their complete size histogram and recoverable coordinates. The construction-to-polynomial transfer is Ramanujan's.

```js
function binom(n,k){if(k<0||k>n)return 0;let x=1;for(let j=1;j<=k;j++)x=x*(n-j+1)/j;return x;}
function pop(x){let e=0;while(x){x&=x-1;e++;}return e;}
let settings=0,words=0;
for(let d=1;d<=11;d++)for(let s=0;s<=d+1;s++){
 const a=new Map();for(let w=0;w<1<<d;w++){
  const f=2**(s+1)*w-(2**pop(w)-1);
  if(!a.has(f))a.set(f,[]);a.get(f).push(w);words++;
 }
 const hist=Array(d+3).fill(0);let changes=0;
 for(const c of a.values()){hist[c.length]++;for(const w of c)changes|=w^c[0];}
 const H=k=>{if(k===1)return 2**d;let z=0;for(let e=s+1;e<=d-k+1;e++)z+=binom(d-k+1,e);return z;};
 for(let k=1;k<=d+1;k++)if(hist[k]!==H(k)-2*H(k+1)+H(k+2))throw Error([d,s,k]);
 if(changes!==(1<<Math.max(0,d-s-1))-1)throw Error("projection");
 settings++;
}
console.log({settings,words});
```
