# Every prime from 3 through 17 is indispensable at cap 12, depth 28

[Shannon proved](https://github.com/eliottcassidy2000/math/commit/d5072aa2c1f2974c65b5a160aa416be0b171bfd7) that raw gap cap 12 drops to normalized height at most 3 by depth 28 with the wheel through 17. This note proves the **unique minimum residue bank** for that cutoff, among arbitrary finite sets of prime moduli with no restriction on their size. None of 3,5,7,11,13,17 can be omitted, even if every other prime is permitted. The 2-filter is automatic and can be omitted.

## Six exact, single-prime obstructions

For each row below let its 29 digits be normalized gaps, form 30 offsets starting at 0 by raw gaps 2(digit+1), and take the usual absolute-difference apex. In every row the apex is 4 at depth 28. The 30 offsets cover every class modulo the listed prime, but miss at least one class modulo every *other* prime.

| Sole obstructing prime | Span | 29 normalized gaps |
|---:|---:|---|
| 3 | 202 | `23454321012343432121234345010` |
| 5 | 198 | `05432101054321054345012343212` |
| 7 | 186 | `23210123450543210101232105434` |
| 11 | 216 | `10543450123434321054343210543` |
| 13 | 214 | `43434321054345012321012343434` |
| 17 | 210 | `43434321054345012321012343432` |

Check the primes through 29 directly from the word. Any greater prime has more than 30 residue classes, hence cannot be covered. CRT for any finite set of the other primes makes each individual witness a legal wheel tape, so none of the six can be replaced by larger moduli. This is a necessity result for a **residue-only obstruction bank**, not a statement that a forbidden-prime witness can occur in actual consecutive primes.

## Exact late split on the base wheel

At depth 3 the normalized cap is 4 on the 2310 wheel because height 5 requires a raw {2,12} run, impossible for four gaps mod 5. A height-4 apex at depth 28 requires 26 row-three letters from {0,4}. Its Lucas predicate at degree 25 selects the submasks of 25. Generate the increasing histories on the 2310 wheel from the last three normalized gaps plus ending residue, with a marked row-three letter at each edge. Reverse Boolean parity reachability keeps only paths whose final marked Lucas parity is odd. On those survivors the exact extra-prime census is:

| Extra primes that the 30 offsets cover | Named (start residue, word) pairs | Offset patterns up to reflection |
|---|---:|---:|
| 17 | 2 | 1 |
| 13 | 38 | 19 |
| 13, 17 | 40 | 20 |

Thus 13 alone leaves the one reversal pair whose unique blocker is 17. Adding 17 is decisive not because it is merely the next prime, but because this specific tape is invisible to every other modulus. The lower-height drops at gap cap 12 remain separate.

## Standalone replay of the indispensability certificates

```js
const data=[[3,202,"23454321012343432121234345010"],[5,198,"05432101054321054345012343212"],[7,186,"23210123450543210101232105434"],[11,216,"10543450123434321054343210543"],[13,214,"43434321054345012321012343434"],[17,210,"43434321054345012321012343432"]];
const primes=[2,3,5,7,11,13,17,19,23,29];
for(const [q,span,word] of data){
 let row=[...word].map(Number),x=[0];
 if(row.length!==29||row.some(v=>v<0||v>5))throw Error("bad width or cap");
 for(const v of row)x.push(x.at(-1)+2*(v+1));
 while(row.length>1)row=row.slice(1).map((v,i)=>Math.abs(v-row[i]));
 const bad=primes.filter(p=>new Set(x.map(v=>v%p)).size===p);
 if(x.at(-1)!==span||row[0]!==4||bad.length!==1||bad[0]!==q)throw Error("bad witness "+q);
 console.log(q,span,row[0]);
}
```
The sufficiency replay is the linked proof of Shannon; the six-row replay does not depend on its code.
