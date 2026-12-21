# One wrong bit and one erasure: a doubled-cycle bank that stops at depth 27

On the [actual 128-lane prime fibre at depth 25](https://github.com/eliottcassidy2000/math/blob/cb39126bca1bf0be1dcb9aeedceac253ba51eecc/research/weil-gilbreath-depth25-full-chord-fibre-and-optimal-prefixes.md), twelve bits correct one wrong report and one announced erasure while stopping at **depth 27**. The sharp last row is 31 if all eight phase bits are compulsory ([systematic depth theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/7103613d719683bdc961b2ebaac957c868546e77/concepts/marked-path-jet-comparison/gilbreath-sharp-mixed-fault-systematic-depth.md)). We keep just four base reads. No 12-read fixed bank can stop at depth 26: the [adjacent-pair cycle bound](https://github.com/eliottcassidy2000/math/blob/66c56c618aa74506fdf07274b68e2d95af44f4b7/research/weil-gilbreath-two-row-cycle-sharp-budget-and-depth27-bank.md) forces 16. This is a fixed-bank depth conclusion, not an adaptive-depth exclusion.

## Graph lower bound through the first three rows

Draw an anchor vertex * with value fixed at zero. Base reads are edges to the anchor; first and second later rows are edges of spans one and two because D=1+E, D^2=1+E^2 in F2. Distinct physical readings can yield parallel edges. Every nonzero even support of phase flips must cross at least four edges. Flipping all h phases (h even) shows that the anchor's degree is at least four.

Let M be the number of reports. Taking two-phase supports shows that if a phase has degree 0 then each other phase has degree at least 4, and if it has degree 1, each other phase has degree at least 3. In either case degree summation gives 2M>=8(h+1)/3 for h>=2. Otherwise partition phases into a of degree 2, b of degree 3, and c of degree at least 4. The degree-2 phases can only be connected to degree-at-least-4 phases or the anchor: a two-phase support across such an edge would otherwise have cut size at most three. The high-degree group, counting the anchor, therefore has total degree at least max(4c+4,2a). Thus

    2M >= 2a+3b+4c+4,       2M >= 4a+3b.

Taking two thirds of the first inequality and one third of the second gives

    M >= 4(h+1)/3 + b/6.

In particular ceil(4(h+1)/3) reads are needed, even if pair XORs can use arbitrary spans. When h=3k-1 and equality holds with k>=3, all high vertices (including the anchor) have degree 4, c=k-1, b=0, and every low vertex has degree 2 with two high endpoints. Suppress the low vertices; the resulting core is four-regular and must be four-edge-connected. Indeed, a cut with one to three core crossings can choose on which side to place the intermediate vertex of a crossing path, changing parity without changing its cut cost. A disconnected core has a component away from the anchor with cut zero. If that component has odd phase size, add a low vertex from the anchor component to get an even cut of size two. Conversely a four-edge-connected core suffices: splitting its hubs costs at least four, and flipping only leaves costs two per leaf. In particular no loop survives in a core with at least two hubs. At h=8 the only abstract equality core is the double triangle: three hubs of degree four imply two edges between each pair.

## A physical equality bank

For any odd k>=3, take a cycle on k hubs, with two edges on each side; subdivide each edge once. Use one hub as the anchor and put the other hubs at phase positions 3i-1, i=1,...,k-1. In each gap place its two leaves consecutively. Edges either connect to the anchor or have physical span one or two, exactly the three allowed types. This realizes 4k reads, matching the lower bound on a full even fibre with h=3k-1. In the dyadic setting this applies to every h=2^m with odd m>=3, e.g. h=8,32,128. A lane containing all h base positions suffices.

At h=8 the bank is particularly simple (zero-based positions):

    Depth 25: 0, 1, 6, 7
    Depth 26: 1, 2, 4, 5
    Depth 27: 0, 2, 3, 5.

The named reports have distance exactly four on all 128 verified phase lanes. Twelve attempts are globally minimal, even for arbitrary adaptive questions: follow a first-query erasure and then the one-wrong-bit counting argument, as in [Neményi's unrestricted-depth bank](https://github.com/eliottcassidy2000/math/blob/e90d4b1e36c78769177a62552e705c06f47db194/research/nemenyi-gilbreath-depth25-twelve-read-erasure-repair.md). This is not Shannon's minimum-number-of-later-reads comb: the shallow bank uses eight later reports rather than four.

The typed archive connections are useful here. The [tournament homology note](https://github.com/eliottcassidy2000/math/blob/3ab225f2b051f55b41ed389088c20fb6ae5b6cd7/01-canon/theorems/THM-290-beta1-beta3-seesaw-proof.md) motivates separating cycle memory from higher faces; the graph here uses only a cut and a parity constraint, and invokes none of the note's proposed higher homology conclusion. The [bounded moment test](https://github.com/eliottcassidy2000/math/blob/5cdee166bfad1d2f5ba3dd43d6fa9c01e3214c1d/01-canon/theorems/THM-1740-gmc2-on-bounded-charge-and-degree-is-a-finite-grobner-test.md) distinguishes a fixed-degree test from uniform control; here the degree inequality gives the all-width lower bound independently of the eight-phase replay. The [terminal five-probe test](https://github.com/eliottcassidy2000/math/blob/7df16530a82777864c7938f904e72b3d69fc7a0b/research/euler-chan-pak-terminal-fixed-width-five-probe-test.md) recovers different data at one fixed width using a mixed difference, much as a span-two query here is an actual new observation. This is a parity repair, not an integer-height or prime-run theorem.

```js
function bank(k){
 const h=3*k-1,A=[];
 for(let g=0;g<k;g++){
  const L=g===0?-1:3*g-1,R=g===k-1?-1:3*g+2;
  for(const x of [3*g,3*g+1])for(const y of [L,R])
   A.push(y===-1?[0,x]:[Math.abs(x-y),Math.min(x,y)]);
 }
 if(A.length!==4*k || A.some(([d,i])=>d>2 || i+d>=h))throw Error("bank");
 return A;
}
const B=bank(3);let min=12;
for(let x=1;x<256;x++){const n=x.toString(2).replace(/0/g,"").length;if(n%2)continue;
 let w=0;for(const [d,i] of B)w+=(x>>i^(d?x>>(i+d):0))&1;
 min=Math.min(min,w);
}
if(min!==4||bank(11).length!==44)throw Error("replay");
```
