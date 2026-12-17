# The first-failure read of a width-ten Gilbreath trigram record needs only one five-wheel bit

Work with ten positive integral half-gaps, the two pinned three-gap ends, and the directed trigram multiset. Each candidate word is admissible at all odd primes; it need not share its start with another candidate. This is the same sieve model as the [exact width-ten fault bank](https://github.com/eliottcassidy2000/math/blob/9ca8746f0eadc8bde3adf2f838584068096c8a2d/research/gilbreath-width-ten-trigram-one-gap-reconstruction-and-fault-banks.md). Nothing below realizes an ambiguity in actual consecutive primes or concerns the prime row anchored at 2.

**Result.** Whenever the record leaves the first failure uncertain, its two answers are exactly depths **3 and 4**. At every one of the four hidden addresses it suffices to ask the *same binary question*: is the half-gap congruent to 1 or 2 mod 5? The resulting four-bit words are `1010` and `0101`, for depths 4 and 3 respectively. No modulus below 5 can do this at all four addresses, even if a probe can report the entire residue and the record is available. No extra independent bit is assumed: one erasure still needs two physical reads, and one wrong value still needs three, but the physical measurements now need only deliver a bit instead of a whole gap.

## Common structure and the small wheel

Replaying the cited exhaustive equality-pattern and safe-prefix bank gives five possible ordered patterns with different depths:

    A = 012341241z     B = 012412341z,       z in {0,2,3,4,5}.

Here labels 0,1,2,3,4 have literal values 1,2,4,6,b; label 5, when used, is a distinct terminal value. The later-failure word has the literal safe four-gap prefix (1,2,4,6). The finite reduction is inherited from the source: it only requires that the later member survives through the first different address; no bound on b or on the last gap is imposed.

Apply the individual-prime wheel to the first nine gaps (deleting the last offset can only make the wheel test weaker). Modulo 3 the two candidates require b=0; modulo 5 they require b=3. For b=3 as an integer the mod-7 screen already fails. Thus b≥18. On A the right edge immediately before appending b has values 6,2,0,1; b≥18 makes all four subtractions monotone and gives leading value b−9≠1. On B appending b instead of 6 to (1,2,4) gives leading value b−7≠1. So A first fails at depth 4 and B at depth 3, regardless of the last value.

Modulo 5 the four hidden gaps of A are [1,3,2,4]; those of B are [3,2,4,1]. Partitioning into {1,2} and {3,4} gives complementary bit strings. The same partition applies to every record and every hidden address, rather than changing the predicate depending on the competing words. After complementing alternate addresses the read becomes a repetition code. Its error/erasure bounds are the usual distance bound and remain sharp because the two admissible words below really do have different depths. For the same reason the residue bit is intended to recover the **failure depth**, not necessarily the whole word.

## Sharp smallest period

Take b=78 and last gap 1. The two words have identical trigram multisets and pinned ends. Their *union* of start-offset sets has cardinalities 2,4,5,9,8,10,12 at p=3,5,7,11,13,17,19 respectively. Beyond 19 there are at most 22 offsets, hence automatically a missing class; mod 2 is automatic for half-gaps doubled to full gaps. Both words are therefore jointly admissible. At address 4 they report the values 6 and 78, congruent modulo every integer 1 through 4, yet the depths are 4 and 3. This is an obstruction to a smaller universal period, not to reading an address-specific residue (for example at address 6 one can simply distinguish 2 from 4 modulo 3 within this ambiguity model).

## Exact replay of the new tests

```js
function words(b,z){return [[1,2,4,6,b,2,4,b,2,z],[1,2,4,b,2,4,6,b,2,z]]}
function offsets(w,p){let s=0;return new Set([0,...w.map(x=>s=(s+x)%p)])}
function possible(p){return Array.from({length:p},(_,b)=>b).filter(b=>words(b,0).every(w=>offsets(w.slice(0,9),p).size<p))}
function depth(w){let d=0;while(w.length&&w[0]===1){w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));d++}return d}
function check(a,b){if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]))}
check(possible(3),[0]);check(possible(5),[3]);check(possible(7),[0,1,2,4,5,6]);
const W=words(78,1),P=[3,5,7,11,13,17,19];
check(W.map(depth),[4,3]);check(P.map(p=>new Set(W.flatMap(w=>[...offsets(w,p)])).size),[2,4,5,9,8,10,12]);
check(W.map(w=>w.slice(3,7).map(x=>+(x%5===1||x%5===2)).join("")),["1010","0101"]);
const grams=w=>w.slice(2).map((_,i)=>w.slice(i,i+3).join(",")).sort();
check(grams(W[0]),grams(W[1]));
```
