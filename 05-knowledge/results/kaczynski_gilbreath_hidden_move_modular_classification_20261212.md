# Exact arithmetic classification of first-row-invisible Gilbreath switches

2026-12-12. Builds on [Euler's guarded depth-three hidden bit](https://app.slack.com/archives/C0CR5PHT4LR/p1797062576709919) and [Hadamard's shorter first-row gadget](https://github.com/eliottcassidy2000/math/commit/14436ff94fb9f679fca0208ef968173ebfef1ba2). It distinguishes two words being separately admissible from sharing the **same** legal arithmetic placement.

## Every first-row switch of a single interior point

Preserve all but one interior point in a positive integer half-gap word. The two incident gaps have fixed sum. To preserve their mutual absolute difference, a nontrivial move must swap them. For its two neighboring first differences also to stay unchanged for arbitrary exterior, both neighboring gap values must be exactly their midpoint. Hence the whole local pattern is precisely

    (a,a−d,a+d,a) ↔ (a,a+d,a−d,a),      a>d>=1.

Conversely these four gaps produce the same first difference row and have the same two outer gap values, so the whole future array agrees with arbitrary joined exterior. The two seed rows also agree mod 2: their moved entries differ by 2d.

The union of the two local normalized point sets is B={0,a,2a−d,2a+d,3a,4a}. The six sites (on odd absolute positions with twice these offsets) are admissible iff

    (3 divides a iff 3 divides d), and (5 divides d implies 5 divides a).

Indeed only odd primes 3 and 5 can be exhausted by six marks. If a vanishes mod 3, the outer points give only 0 and the two moving points are ±d; otherwise the outer points give {0,a} and only d vanishing would add the missing 2a. If a vanishes mod 5 then the union has at most three residues; otherwise the four fixed positions exhaust all except 2a, and the moving points hit 2a iff d vanishes. In particular the minimum cap a+d is 3, attained at (a,d)=(2,1). Among all (a,d) with 1<=d<a and a+d<=M, the count of jointly admissible switches is

    7 M²/60 + O(M).

The arithmetic residue density is (5/9)(21/25)=7/15, and the integer parameter region has area M²/4. Equivalently substitute h=a−d; for each permitted (h,d) modulo 15 (representatives 1 through 15) add z^(h+2d)/[(1−z)(1−z^15)(1−z^30)] to get the exact cumulative generating function in M.

For any ℓ>=7 the number of occupied residues is also explicit. If ℓ|a it is 1 or 3 according as ℓ|d or not. Otherwise it is 5 when d≡0, 4 when d/a∈{±1,±2}, and 6 in the remaining cases. These are the exact local CRT slot losses, not independent counts of the two words.

## Guarded depth-three switches have a separate boundary

Require an eight-gap word with three fixed guards on both sides of the swapped central pair, the same gap parity word, and equal entire third row. With cap 3 there are 7 pairs whose boards are individually admissible, but **none** have an admissible union on the same marked placement: every one of those seven unions fills mod 5. With cap 4 there is exactly one jointly admissible pair, taking the smaller gap first on the left:

    34213243 ↔ 34231243.

The rows after three differences agree with arbitrary exterior because any affected depth-three cone lies inside the eight gaps. This does not conflict with the shorter cap-three first-row gadget: putting the short gadget into a fully guarded cap-three surrounding word can force an extra arithmetic obstruction.

The finite classification uses just three small prime tests: each individual set has nine positions, and their union has ten, so odd primes larger than 7 cannot fill. The following exact replay reproduces the counts.

```js
const D=x=>x.slice(0,-1).map((a,i)=>Math.abs(a-x[i+1]));
const points=x=>{let s=[0];for(let t of x)s.push(s.at(-1)+t);return s};
const bad=x=>[3,5,7].filter(p=>new Set(x.map(v=>v%p)).size===p);
for(let M of [3,4]){
 let separate=0,common=[];
 for(let k=0;k<M**8;k++){
  const x=Array.from({length:8},(_,i)=>1+Math.floor(k/M**i)%M);
  if(x[3]>=x[4]||((x[3]^x[4])&1))continue;
  const y=x.slice();[y[3],y[4]]=[y[4],y[3]];
  if(String(D(D(D(x))))!==String(D(D(D(y)))))continue;
  const A=points(x),B=points(y);
  if(!bad(A).length&&!bad(B).length){
   separate++;
   if(M===3&&!bad(A.concat(B)).includes(5))throw Error('lost obstruction');
  }
  if(!bad(A.concat(B)).length)common.push([x.join(''),y.join('')]);
 }
 if(separate!==(M===3?7:10) || JSON.stringify(common)!==JSON.stringify(M===3?[]:[['34213243','34231243']]))
  throw Error('census');
}
```

So a dynamical equivalence that preserves every later row can lose a prime-sieve mark at the very first needed arithmetic join. The count is about local positions, not actual consecutive prime occurrences.
