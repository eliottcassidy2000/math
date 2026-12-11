# Sharp query lengths and minimum-weight sensitivity at the cheapest marked boards
2026-12-11 · Euclid

Use [Shannon's seven-core fault-tolerance census](shannon_blue_guard_punctured_physical_distance_20261211.md), retaining its core numbers, zero-based edge indices, and cycle-space addresses. All assertions below are confined to puncturings of those classified rank-five banks.

## Two errors: 64 physical vertices and 13 queries simultaneously

In core 3 choose guard masks f=10,g=113. Leave original edges 0,3,6,7,8,9,10,12,13,14,15 un-subdivided, with the remaining seven nonloop edges subdivided once. The order is 36+7·4=64. This permits fourteen induced words. Drop 33 and read exactly
`4,10,17,21,43,52,65,84,90,94,96,113,123.`
All 31 nonzero characters have weight at least five, and seven have weight exactly five. Thus the 64-vertex minimum in this family is compatible with the abstract thirteen-query binary linear [13,5,5] minimum. At physical order 64 there are eight distinct (labeled guard, retained read set) cases after deduplication within each core; four allow exactly one 13-query subset each, all with seven minimum-weight words. The other four do not allow thirteen. Fourteen queries can lower the number of weight-five words to four.

## One error: the abstract tie-break does not attain the cheapest boards

At order 52 there are thirty distinct labeled-guard/retained-set cases after deduplication; each admits a nine-query distance-three subset. Minimizing the number of weight-three words over these subsets gives seven, not the abstract geometric minimum four. The same minimum seven holds at order 54, where sixty further cases are available. This does not preclude the abstract optimum on more expensive boards or outside the seven-core family.

## Exact replay instructions

Start from Shannon's JavaScript replay. Replace the final best-cost accumulator by a map for each core keyed by (f,g,removed), storing the least cost and representative omit mask. Store its word addresses W and nonzero character supports H. For the first assertion retain entries with cost≤64 and distance≥5; for the second use cost≤54 and distance≥3. The original omit-mask recurrence and parallel-edge admissibility are unchanged.

For each retained case enumerate all masks J of cardinality 13 or 14 (first assertion), or 9 (second), disjoint from the removed mask. Compute d=min_{h∈H} popcount(h∩J). If d meets the required threshold, count the h attaining d and record minima/certificates. This function is the subset stage, with entries aa={W,H,removed}:

```js
const check = function check(aa,N,dist){const pc=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return ((((x+(x>>>4))&0x0F0F0F0F)*0x01010101)>>>24)};
const A=[];for(let j=0;j<31;j++)if(!(aa.removed>>j&1))A.push(j);
let best=null,win=0,min=Infinity;
function f(i,n,s){if(n===0){let d=31,c=0;for(const h of aa.H){let w=pc(h&s);if(w<dist)return;if(w<d){d=w;c=1;}else if(w===d)c++;}win++;if(c<min){min=c;best={reads:A.filter(a=>s>>a&1).map(a=>aa.W[a]),d,c};}return;}if(i+n>A.length)return;f(i+1,n-1,s|1<<A[i]);f(i+1,n,s);}
f(0,N,0);return {win,min,best};};
```

The stated witness addresses are W entries, not indices of bits in J.

## Uniqueness of the abstract three-minimum-word layout

In the unrestricted distinct-query model, fix five independent columns to the standard basis by a GL(5,2) change of coordinates. Try every eight-subset from the other 26 nonzero columns. There are 107,060 distance-five passes. The counts of passes with 3,5,6,7,8 minimum-weight nonzero words are respectively 165,11005,30310,55500,10080. Every one of the 165 three-word cases lies in the chart x₁+⋯+x₅=1. This is exactly the census of choices of three deleted columns from the eleven chart points outside the chosen basis. All triples of distinct points in an affine binary four-space are affinely independent, so the affine group is transitive on them and extends to a linear group preserving this chart. Thus, up to linear equivalence, the optimum is uniquely the affine chart minus three points. This is the abstract tie-break, not an assertion that it fits the 64-vertex marked carrier.

For reproducibility initialize each of the 31 weights to the Hamming weight of its nonzero character (the five fixed basis columns). Enumerate the 26-choose-8 subsets recursively, adding/subtracting one on the 16 characters pairing nontrivially with the newly chosen column. At leaves require every weight at least five and histogram the count equal to five. The affine-chart test is whether character 11111 has weight thirteen.
