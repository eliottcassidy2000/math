# Three-row Gilbreath readouts: exact fault capacity at every lane width

[Gauss's eight-cell adaptive two-lie policy](https://github.com/eliottcassidy2000/math/blob/1eca91f9a541bacd71a4adfb20f14974e9ea6cd7/research/gauss-gilbreath-two-lie-depth27-short-lane-fourteen.md) makes a short-window distinction. Here we separate **which window widths can ever work** from the number of queried cells needed within a viable width. This uses the [exact versus noisy trace card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) and the adjacent-pair and span-two graph viewpoint in [Weil's shallow mixed-fault construction](https://github.com/eliottcassidy2000/math/blob/a78e9b24bffc66558f929d90a13d7886ea02d287/research/weil-gilbreath-optimal-shallow-mixed-fault-doubled-cycle.md).

Let h≥6 be even, the underlying phase word range over the full even-parity fibre, and the visible starting lane have L cells. Read all available named cells in the first three rows, of lengths L,L−1,L−2 (truncate negative lengths to zero). Reports are the singleton phase, adjacent XOR, or distance-two XOR, taken at the available positions modulo h. Equivalently, they are edges to a ground node, edges in the phase cycle, and edges in its square. Let d(h,L) be the Hamming distance between closest distinct full readouts. Exactly:

    L≤h−2 : d(h,L)=0.
    L=h−1 : d(h,L)=3.
    L=q h+r, q≥1, 0≤r<h:
      d(h,L) = min(L, 8q + { −3 if r=0; −1 if r=1;
                             +3 if r=h−1; 0 otherwise }).

Consequently one can recover with e wrong reports and s announced erasures **if and only if** d(h,L)≥2e+s+1, regardless of whether queries are chosen adaptively. The positive direction uses all available cells. For the negative direction choose a closest pair, erase up to s differing positions, and divide the remaining at most 2e differences between the two sources. The whole shared transcript then answers any query policy. This is a feasibility boundary, not a claim that reading the entire bank is necessary whenever it works.

For the [actual h=8 phase fibre](https://github.com/eliottcassidy2000/math/blob/cb39126bca1bf0be1dcb9aeedceac253ba51eecc/research/weil-gilbreath-depth25-full-chord-fibre-and-optimal-prefixes.md), the distances at widths 7 through 15 are

    3, 5, 7, 8, 8, 8, 8, 8, 11.

So widths 8 and 9 are the sharp feasibility thresholds in these three rows for two and three lies respectively. Four or five lies need all fifteen starting cells; at fourteen cells those budgets are impossible even with arbitrarily many allowed reads or feedback. This reuses the same actual phase witnesses, cropped to a shorter lane. It does not make a statement about integer heights.

## Proof

A nonzero difference is an even subset U of the h phase labels. The full-period score A(U) is |U| plus the cut in the squared cycle C_h². If U is proper, both shores have at least two vertices and the cut has size at least six. To see this, let the circular adjacent boundary have size 2j. If j≥3, it alone suffices. If j=2, either the span-two cut contributes at least two or the indicator is constant on each parity class; the nonconstant latter case is alternating and would give j=h/2≥3. The span-two cut is even because it is the total of two cycle cuts. If j=1, the two arcs each have length at least two and precisely four span-two edges cross. It follows that A(U)≥8, with equality at any adjacent pair. The all-ones word sees only the L base reports, giving the separate cap L.

Now let L=qh+r and consider proper even U. At r=0 the complete pool is q full periods minus one adjacent wrap edge and two distance-two wrap edges. This loses at most three and the pair {0,1} loses all three. At r=1 the pool is q full periods minus the distance-two edge (h−1,1) plus a base read at 0. The pair {1,2} loses one and gets no added score. At 2≤r≤h−2 the added reports after q periods are exactly the singleton and path-square edges on the prefix 0,…,r−1. The pair {r,r+1} avoids them all. At r=h−1 the same added prefix misses only phase h−1, so U meets that prefix. If the meeting subset has at least three elements, the added base score is already three. A singleton has at least two incident path-square edges, and a two-element proper subset cuts at least one path edge. Thus the added score is at least three, with equality at {h−1,0}, whose only prefix phase is the endpoint 0. These explicit pairs attain the four lower bounds in the formula.

Finally at L≤h−2 two invisible phases can flip together. At L=h−1 the same prefix argument gives at least three, and the flip {h−1,0} attains it. The replay exhausts all nonzero even differences at every tested length through three periods, for h=6,8,10,12,14,16.

```js
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
function predicted(h,L){if(L<=h-2)return 0;if(L===h-1)return 3;
 let q=Math.floor(L/h),r=L%h;return Math.min(L,8*q+(r===0?-3:r===1?-1:r===h-1?3:0))}
function observed(h,L){let min=Infinity;for(let x=1;x<1<<h;x++)if(!(pc(x)&1)){
 const bit=j=>x>>(j%h)&1;let w=0;
 for(let j=0;j<L;j++){w+=bit(j);if(j+1<L)w+=bit(j)^bit(j+1);if(j+2<L)w+=bit(j)^bit(j+2)}
 min=Math.min(min,w);}return min}
let tested=0;for(let h=6;h<=16;h+=2)for(let L=1;L<=3*h;L++){
 if(predicted(h,L)!==observed(h,L))throw Error([h,L,predicted(h,L),observed(h,L)]);tested++;
}console.log(tested);
```
