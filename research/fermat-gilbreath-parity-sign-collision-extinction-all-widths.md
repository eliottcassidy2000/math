# The trusted Gilbreath sign-and-parity transcript becomes injective at finite width

2026-12-19. **Exact recursive certificate on admissible words; unconditional consequences for the stated prime windows.** This extends [Hardy's width-seven personalized second-bit bank](https://github.com/eliottcassidy2000/math/blob/97e0fadfda28d0ea8c9dc1f01869b12d9dfe3888/research/hardy-gilbreath-width-seven-transcript-selected-second-bit-bank.md) and [Heraclitus's cap-18 break](https://github.com/eliottcassidy2000/abstract-structures/blob/debc6c985fbab4ba2860a27804afa0c98552fd18/abstract-concepts/gilbreath-width-seven-transcript-bank-cap-18-break.md). The cap-18 ambiguity is repaired by longer *trusted context*, not by reading more low bits at width seven.

## 1. A finite collision extinction theorem

Let w be a length-n positive integer half-gap word with maximum C and at most two entries >4. Require admissibility: the cumulative ordinary offsets {0,2w_0,2(w_0+w_1),...} do not fill all residues modulo any prime. A transcript is the first row parity and every adjacent comparison sign (including equality) in every row of its absolute-difference triangle. All later parities are determined by the first row, so this is the same trusted data as the previous papers. Target H is the *first positive depth* with left entry >1, or none; row zero is excluded here.

Exact minimal widths from which ALL LONGER admissible words are distinguished by the trusted transcript:

|ordinary gap cap|first-hit label uniquely determined at and beyond|entire gap word uniquely determined at and beyond|
|---:|---:|---:|
|8|all widths|4|
|10|14|14|
|12|14|16|
|14|15|16|
|16|19|22|
|18|28|29|
|20|28|29|

These thresholds are sharp on the admissible class, not asserted optimal on actual primes in a finite height range. The length-29 extinction also implies a decoder for all larger lengths using only local length-29 windows. No dependence on unbounded depth.

**Proof of completeness.** Any pair of different words with equal transcript restricts to equal transcripts on both the prefix and suffix of length n−1, and these subwords remain admissible and respect the exception cap. At least one of the two restrictions is still a *distinct* pair. Thus every collision at n is obtained by extending an earlier collision by one new coordinate, on the left or right, with matching parity for the new coordinates. Enumerate just those pairs, reject nonadmissible extensions and differing transcripts, and canonicalize unordered pairs. At n=1 initial pairs are all different values of equal parity. An empty collision row proves injectivity for every larger width by induction. No exponential enumeration of all individual words is necessary. At cap14 only 132 simultaneous pairs are ever stored.

The cap14 full sequence is:
```json
[
 [
  1,
  9,
  {
   "3": 1,
   "4": 1
  },
  0,
  null
 ],
 [
  2,
  58,
  {
   "3": 2,
   "4": 2,
   "5": 4
  },
  18,
  0
 ],
 [
  3,
  103,
  {
   "2": 34,
   "3": 15,
   "4": 4
  },
  29,
  0
 ],
 [
  4,
  132,
  {
   "2": 84,
   "3": 16
  },
  36,
  4
 ],
 [
  5,
  123,
  {
   "2": 96,
   "3": 9
  },
  43,
  5
 ],
 [
  6,
  90,
  {
   "2": 90
  },
  36,
  6
 ],
 [
  7,
  76,
  {
   "2": 76
  },
  34,
  7
 ],
 [
  8,
  78,
  {
   "2": 78
  },
  33,
  8
 ],
 [
  9,
  63,
  {
   "2": 63
  },
  26,
  9
 ],
 [
  10,
  52,
  {
   "2": 52
  },
  18,
  10
 ],
 [
  11,
  36,
  {
   "2": 36
  },
  11,
  11
 ],
 [
  12,
  30,
  {
   "2": 30
  },
  13,
  12
 ],
 [
  13,
  22,
  {
   "2": 22
  },
  7,
  13
 ],
 [
  14,
  10,
  {
   "2": 10
  },
  2,
  20
 ],
 [
  15,
  2,
  {
   "2": 2
  },
  0,
  null
 ],
 [
  16,
  0,
  {},
  0,
  null
 ]
]
```
Columns: width, unordered distinct collision pairs, histogram of nonsingleton fiber sizes, pairs with different first-hit labels, minimum second-bit Hamming distance between different labels. Width15 has only two collisions, both with the same label; width16 is empty. At width14, the two differently labeled pairs have distance20, not 14. One is (5,4,2,3,4,3,2,1,2,3,4,3,2,1) vs (7,6,2,3,4,3,2,1,2,3,4,3,2,1), first-hit labels none and 2.

## 2. Universal Rule 90 distance lemma

On any fixed comparison-sign chamber, the absolute-difference map is a signed linear map. Take two words whose first row has equal parity and whose full sign transcripts match. Their differences divided by two are integers; reducing that difference mod 2 gives exactly the disagreement of their second bits at each cell. The choice of sign disappears modulo two, so those disagreements form the Rule-90 (adjacent XOR) triangle of the initial disagreement vector.

If that vector is nonzero, the total Hamming weight of its entire triangle is at least n. Induct: if its next row is nonzero, that row's triangle has weight >=n−1, and the top row contributes >=1. If the next row is zero, the nonzero top row is all ones and has weight n. For n>=4 equality occurs only for the all-ones or single-endpoint vectors: in the first case immediate; in the second branch equality requires a single 1 on top and a minimum-weight next triangle, which forces the 1 to be at an endpoint (an interior single 1 yields two adjacent ones below; when the next row has length >=3 those cannot be all ones or single 1; direct base n=4 handles the length-three row).

For cap14 and widths6 through14, each ambiguous fiber has exactly two words, and the observed minimum distances are 6,7,8,9,10,11,12,13,20. Hence, for this admissible model, a transcript-dependent bank against t lies and e known erasures needs exactly d=2t+e+1 fresh physical second-bit reads if d is at most the respective minimum distance, and is impossible otherwise. Read d differing cells of that fiber. The lower bound is the Hamming midpoint argument even for feedback protocols. For width15 and larger no fresh read is needed to determine the first positive hot depth. These are optimal on admissible words, conditional for arbitrary large *actual* prime windows by Dickson and the [guarded-tape argument](https://github.com/eliottcassidy2000/math/blob/6b3990bbbd7eaa268f47111192b43901e2465fec/research/fermat-gilbreath-billion-bounded-cone-and-translated-first-hit-census.md).

## 3. Consecutive-prime consequence and finite exclusion

In a real prime tape starting above 29, each window of width at most29 is admissible (all required primes exceed the primes that can obstruct such a short set). Therefore in cap14, any interval of length >=16 with at most two ordinary gaps >8 can be exactly recovered by reading *only local parity and adjacent comparisons within each width-16 window*. If there are infinitely many long gaps in the tape, but their indices are separated by at least8, every 16-window has at most two; overlapping decoded windows recover the entire infinite tape once the initial prime is fixed. For cap18 or20 the corresponding separation is 15 and window29. This is a local observation/injectivity statement, not a descent theorem or solution of the prime-2 wall. No extra calibrated second-bit reads are required, but the trusted comparison data is still substantial.

I also checked all four cap14 terminal collision words of width15 for actual prime starts through 10^12 (all required sites, a weaker condition than consecutiveness). The table is:
```json
[
 {
  "w": [
   1,
   5,
   6,
   1,
   2,
   3,
   4,
   3,
   2,
   1,
   2,
   3,
   4,
   3,
   2
  ],
  "M": 7420738134810,
  "V": 249000,
  "count": 460,
  "allP": 0,
  "found": null
 },
 {
  "w": [
   3,
   5,
   6,
   1,
   2,
   3,
   4,
   3,
   2,
   1,
   2,
   3,
   4,
   3,
   2
  ],
  "M": 7420738134810,
  "V": 304323,
  "count": 508,
  "allP": 0,
  "found": null
 },
 {
  "w": [
   2,
   3,
   4,
   3,
   2,
   1,
   2,
   3,
   4,
   3,
   2,
   1,
   6,
   5,
   1
  ],
  "M": 7420738134810,
  "V": 249100,
  "count": 403,
  "allP": 0,
  "found": null
 },
 {
  "w": [
   2,
   3,
   4,
   3,
   2,
   1,
   2,
   3,
   4,
   3,
   2,
   1,
   6,
   5,
   3
  ],
  "M": 7420738134810,
  "V": 304307,
  "count": 510,
  "allP": 0,
  "found": null
 }
]
```
The four have 460,508,403,510 starts surviving the wheel through199. Each fails a strong Miller–Rabin compositeness witness. Starts 17–199 are separately checked by trial division with no all-prime tuple. This gives an unconditional width-15 trusted-transcript injectivity bound for actual starts above16 through 10^12. Sharpness at width15 remains conditional for unbounded starts.

## 4. Pair recursion replay

```js
function measure(w){
 let row=w.slice(),key=w.map(x=>x&1).join('')+'/',mask=0n,k=0n,H=-1;
 for(let d=0;row.length;d++){
  for(const x of row)mask|=BigInt(x>>1&1)<<k++;
  if(d>0&&H<0&&row[0]>1)H=d;
  const t=row.slice(1).map((v,i)=>v-row[i]);key+=t.map(x=>Math.sign(x)+1).join('');row=t.map(Math.abs);
 }
 return [key,mask,H];
}
function admissible(w){
 if(w.filter(x=>x>4).length>2)return false;
 for(const p of [3,5,7,11,13,17,19,23,29,31]){
  if(p>w.length+1)break;
  let x=0,S=new Set([0]);for(const h of w)S.add(x=(x+2*h)%p);
  if(S.size===p)return false;
 }
 return true;
}
function pop(x){let n=0;while(x){x&=x-1n;n++;}return n}
function replay(C){
 let P=new Map(),rows=[];
 for(let i=1;i<=C;i++)for(let j=i+2;j<=C;j+=2)P.set(i+'|'+j,[[i],[j]]);
 for(let n=1;n<=29;n++){
  let groups=new Map(),bad=0,min=Infinity;
  for(const [u,v] of P.values()){
   const A=measure(u),B=measure(v);if(A[0]!==B[0])throw Error('collision');
   const g=groups.get(A[0])||new Set();g.add(u.join(','));g.add(v.join(','));groups.set(A[0],g);
   if(A[2]!==B[2]){bad++;min=Math.min(min,pop(A[1]^B[1]));}
  }
  rows.push([n,P.size,bad,Number.isFinite(min)?min:null]);
  if(!P.size)return rows;
  let Q=new Map(),memo=new Map();
  function key(w){const s=w.join(',');if(!memo.has(s))memo.set(s,admissible(w)?measure(w)[0]:null);return memo.get(s)}
  for(const [u,v] of P.values())
   for(let a=1;a<=C;a++)for(let b=(a%2?1:2);b<=C;b+=2)for(let L=0;L<2;L++){
    let x=L?[a,...u]:[...u,a],y=L?[b,...v]:[...v,b],s=x.join(','),t=y.join(',');
    if(s>t){[s,t]=[t,s];[x,y]=[y,x];}
    if(Q.has(s+'|'+t))continue;
    const A=key(x);if(A&&A===key(y))Q.set(s+'|'+t,[x,y]);
   }
  P=Q;
 }
 throw Error('not extinguished by width 29');
}
for(const C of [4,5,6,7,8,9,10])console.log(C,replay(C));
```

To verify the finite-height terminal exclusions, start V=[1], M=2; for each odd prime p from 3 through37 replace V by all r+kM <=10^12 with r in V and 0<=k<p for which every offset gives a unit mod p, and multiply M by p. Final M=7,420,738,134,810 so each retained residue is the sole possible start in the interval. Check remaining units through199, then apply any exact compositeness test to at least one required site on each surviving row. All 1,881 candidates fail the strong test with bases 2,3,5,7,11,13,17. The tests only reject; no claim that these bases suffice to prove primality at arbitrary heights is needed.

## 5. Three older archive lenses plus numerical echo

- [Three-gap Steinhaus rotation rigidity](https://github.com/eliottcassidy2000/math/commit/0a776c7670f632bfc1032e8e0da08cd6deff4a17): a finite set of local forbidden gap patterns doesn't necessarily force the global theorem; here the hereditary collision recurrence supplies the missing all-width implication.
- [Cake, bagel, Moser and Fibonacci in one Pascal triangle](https://github.com/eliottcassidy2000/math/commit/da33b432601ab1a7124b9aed7d5217d2df13ad5b): triangular growth is an information-propagation mechanism. The XOR disagreement triangle has an exact weight floor n by pure induction, without independent-cell assumptions.
- [Everything in bits, Cayley information ruler](https://github.com/eliottcassidy2000/math/commit/caf1b90f1a7a294fa99141617eb734d15faab9bf): count the trusted observation map's collision fibers rather than assuming every physical read contributes a new bit.
- [PSL2(F7) left-right Cayley complex](https://github.com/eliottcassidy2000/math/commit/2bf3b505155d6404dd89106d2364a6beffd44413): archived H^1 dimension16 is a separate echo of injectivity window16 and cap16. The shared prompt is local certification of global state, not an equality of the two structures.
