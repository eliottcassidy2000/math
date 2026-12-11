# The exact four-update discrepancy Helly number is five

Complete the [joint-language antichain calculation](https://github.com/eliottcassidy2000/math/commit/0504e43fb2005e5112165b4dc541934499261515) at horizon four. The 128 raw backgrounds have exactly **13,691** inclusion-minimal families that do not admit an infinite common discrepancy word. The largest have **five** backgrounds. There are 192 such five-background obstructions; in 32 of them every proper subfamily can actually merge to a common raw suffix, so all proper subfamilies have a common continuation of full suffix growth. The analogous exact upper bound at horizon five remains open here.

## Full census, including first failed width

| Size | Minimal incompatible families | First failed widths and counts |
|---:|---:|---|
| 2 | 6054 | 1:3500, 2:1723, 3:488, 4:226, 5:66, 6:24, 7:19, 8:8 |
| 3 | 4092 | 2:3, 3:109, 4:644, 5:810, 6:818, 7:856, 8:462, 9:214, 10:104, 11:48, 12:12, 13:12 |
| 4 | 3353 | 6:127, 7:418, 8:966, 9:770, 10:244, 11:288, 12:500, 13:40 |
| 5 | 192 | 7:16, 8:144, 9:32 |

For example the five labels {16,20,25,32,44} first fail at width 9, and each of its four-label deletions can merge. “Can merge” means there is one word with an admissible realization from every member ending at the same physical suffix, not merely some common word of every length.

## Exact dualization

The persistent antichain has 160 facets and is stable at width 13. The merge antichain is computed using the same labeled predecessor maps but starts from all singleton terminal sets, rather than the full terminal set. Its induced downsets increase with width (after merging, append any common continuation from the merged state), so equality in consecutive rounds certifies closure. It stabilizes at width 18 with 158 facets.

The minimal incompatible families are the minimal hitting sets of the complements of the 160 persistent facets. Start at {empty}. For each facet F, keep already incompatible sets x not contained in F; for each remaining x add one element outside F, then minimize under inclusion. This is exact: every set hitting all the old complements contains an old minimal hitting set, and if that minimal set missed the new complement, any extension satisfying the new requirement contains one of the generated additions. Supersets can therefore be discarded at every step. This computes all sizes, rather than just searching for a large witness.

For an exact replay, use the predecessor implementation in the linked antichain note. In its loop, initialize with `bit.slice().reverse()` rather than the full mask to obtain merge facets, then use this dualization on the persistent facets:
```js
function nonfaces(facets, bit) {
 let H=[0n];
 for(const f of facets){
   const keep=new Set(), extend=[];
   for(const x of H) (x&~f) ? keep.add(x) : extend.push(x);
   const dominated=x=>{
     for(let s=(x-1n)&x;s;s=(s-1n)&x)if(keep.has(s))return true;
     return false;
   };
   const G=[];
   for(const x of extend)for(const b of bit)
     if(!(f&b)&&!dominated(x|b))G.push(x|b);
   for(const x of [...new Set(G)].sort((a,b)=>a<b?-1:a>b?1:0))
     if(!dominated(x))keep.add(x);
   H=[...keep];
 }
 return H;
}
```
Ascending order in the second pass guarantees a proper subset is considered before its supersets. For each returned mask x, find the first layer with no facet containing x; for the full-growth test check whether every one-bit deletion fits a merge facet. This keeps first-failed width and eventual incompatibility as different fields.

## Archive draws

- [Bounded carried-Snaky transversals](https://github.com/eliottcassidy2000/math/commit/90a35bf186a1f76711956688e00fdd1c4a12b883): take the complementary hitting-set problem rather than scanning families by size.
- [Transversal-matroid CRT locality](https://github.com/eliottcassidy2000/math/commit/69a6a7356a3440b92ac91c637363a7be9e12d5ef): retain proper-subfamily witnesses to distinguish minimal failure from inherited failure.
- [Regular tournament slab geodesics](https://github.com/eliottcassidy2000/math/commit/42179b96bab66f8534072988dbcd376fccd7a595): separate existence of paths from the stronger requirement of reaching the same marked endpoint.
