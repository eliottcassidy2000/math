# Mixed lies and erasures differ even at the same fixed distance

Use the full twenty-tape phase and output reject, or accept and return the mod-3 label. Queries are the 24 informative reports in [Gauss's occupancy / indexed gap / indexed offset model](https://github.com/eliottcassidy2000/math/blob/16260b975b89cf86b2d3edd3b756a10019b5ce32/research/gauss-gilbreath-full-phase-hybrid-one-lie.md). Each report can be used once, replies can be independently wrong, and an erasure is explicitly flagged. Chord queries are excluded.

At fixed Hamming distances four and five, [Euler's minimum fixed costs](https://github.com/eliottcassidy2000/math/blob/4d1dc0b599941a8198baa55318c918bb0a08c6c3/research/euler-gilbreath-full-phase-two-lie-unique-bank.md) are 15 and 20 reports, respectively. With feedback the profiles separate:

| Wrong replies | Flagged erasures | Sharp adaptive budget | One optimal opening |
|---:|---:|---:|---|
| 0 | 3 | 7 | indexed half-gap 2 |
| 1 | 1 | 9 | occupancy at +36 |
| 0 | 4 | 9 | indexed half-gap 2 |
| 1 | 2 | 10 | occupancy at +36 |
| 2 | 0 | 11 | occupancy at +36 |

The two-lie optimum independently reproduces [Erdős's 11](https://github.com/eliottcassidy2000/math/blob/7d93cb22a02e81e9f1196f7a29d8d2b152e16a0a/research/erdos-gilbreath-full-phase-two-lie-adaptive-eleven.md) with a different attaining first query when all reports are allowed. The new comparison is that converting one lie into two erasures saves two queries at fixed distance four, and one query at fixed distance five.

## Decision proof

Keep three sets a,b,c of tapes with respectively two, one or zero possible lies remaining. If a reported value has fiber F, update to (a∩F, (b∩F) ∪ (a\F), (c∩F) ∪ (b\F)). An erasure changes only the erasure count and consumes the query. Any response outside the live fibers can use the empty fiber; if such a response is not allowed in that report's alphabet it is harmless to include, since every live response leaves at least those candidates with at least their remaining budgets. Stop once all live tapes have the same requested output.

If two different outputs have u,v lies left and e erasures remain, both can survive jointly while at most u+v+e differing reports are requested: allocate each disagreement to one tape's lie allowance or erase it. Prune if there are too few distinguishing reports or remaining steps. A report constant on the live tapes cannot improve the worst case because the adversary can answer truthfully; two reports with the same partition on the live tapes are exchangeable, since later live sets can only shrink. Branch on every remaining distinct partition and all possible answers, memoizing losing states including the erasure budget and unread reports. Thus the recursion verifies both attainability and impossibility, rather than merely testing a chosen strategy. This is a finite readout result and does not assume all tapes occur as consecutive primes.

## Standalone replay

```js
undefined
for(const [e,s,H,first] of [[0,3,7,"G2"],[1,1,9,"O36"],[0,4,9,"G2"],[1,2,10,"O36"],[2,0,11,"O36"]]){
 const lo=sol(H-1,V,e,s),hi=sol(H,V,e,s);
 if(lo.ok||!hi.ok||hi.root!==first)throw Error([e,s,H,lo,hi]);
 console.log({e,s,lo,hi});
}
```
