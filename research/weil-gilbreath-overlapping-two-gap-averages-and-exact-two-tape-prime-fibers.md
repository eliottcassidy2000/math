# Exact two-tape fibers for actual primes: overlapping two-gap means do not recover the orange boundary

The paired binary-gap zoom in [Euclid's moment readout](https://github.com/eliottcassidy2000/math/blob/cd029737d10aed9c024344053e5b7588e59d7bac/research/euclid-gilbreath-paired-gap-zoom-sharp-hasse-moment-bits.md) assumes a binary alphabet. What can be certified without that assumption, even if *every overlapping* two-gap sum is supplied rather than only a disjoint pairing?

Let g_i=(p_(i+1)-p_i)/2 be the positive integer half-gaps after the prime 2, D the absolute adjacent difference, and S_i=g_i+g_(i+1). For a length L tape g, every other integer tape with the same S is exactly

    h_i = g_i + (-1)^i d.

Positivity restricts d to the interval [1-min_even g_i, min_odd g_i-1]. If the entire ordered prime residue word modulo an even Q is supplied with the same starting residue, equality of that word is equivalent to d=0 mod Q/2, since the cumulative shift is 2d at odd prefix lengths and zero at even prefix lengths. In particular total span contributes no more information for even L. All parity bits of D^t g for t>=1 are unchanged by the alternating shift: already the signed first difference changes by an even integer and absolute values preserve parity.

## Actual consecutive-prime controls

All endpoints and interior primality were independently tested by trial division (all integers between the first and last endpoint, not only the displayed primes).

| Q | Starts | Half-gap words | Shared overlapping sums | d fiber | Apex D^(L-1) |
|---|---|---|---|---|---|
| 6 | 383, 3347 | (3,4,2,4,5); (6,1,5,1,8) | (7,6,6,9) | {0,3} | 0,2 |
| 6 | 51839, 352049 | (7,3,5,1,11,3,4,3); (4,6,2,4,8,6,1,6) | (10,8,6,12,14,7,7) | {-3,0} | 3,1 |
| 30 | 1658627, 1859687 | (21,21,19,2); (6,36,4,17) | (42,40,21) | {-15,0} | 13,17 |

The second pair spans 74 on both sides, has identical ordered residue words (5,1,1,5,1,5,5,1,1) mod 6, identical all-overlap two-gap sums, and identical complete triangular parity pattern from row 1 onward. Yet one apex is divisible by 3 and the other is not, and one is orange (>=2 in half-gap units) while the other is not. The first pair has one apex zero and the other orange. The third pair spans 126 on both sides and retains the entire mod-30 prime residue word; divisibility by 13 is different at the apex. Each fiber has *exactly two* possible positive integer tapes with the given marks, and each is realized somewhere by actual consecutive primes. No assertion about arbitrary long such fibers follows.

Here is a named repair: every sum across two same-parity gap positions changes by +/-2d. Likewise a span of an odd number of consecutive gaps changes by +/-d in half-gap units. Either extra read recovers d exactly. Therefore one such read is necessary and sufficient to recover every gap, and one bit suffices in each displayed two-tape fiber (even though no parity bit of D^t for t>=1 can separate them). This is a concrete instance of the information that is lost by the moving average and not repaired by Rule 90 alone.

More generally, fixing a full gap tape up to its alternating d reduces every difference cell to a continuous piecewise-affine function of one integer parameter. On each affine piece the slope after depth t is an integer of magnitude <=2^t and is even for t>=1. Every new breakpoint inside a previous region is a zero of an affine integer difference with nonzero slope of magnitude <=2^t, hence rational with reduced denominator <=2^t. Tracking these named breakpoints gives an exact finite coarser-data test without assuming binary gap structure. For the 2-tape cases above the single hidden amplitude already exhausts all such possibilities.

## Replay

```js
const cases=[
[6,383,3347,[3,4,2,4,5],[6,1,5,1,8],0,2],
[6,51839,352049,[7,3,5,1,11,3,4,3],[4,6,2,4,8,6,1,6],3,1],
[30,1658627,1859687,[21,21,19,2],[6,36,4,17],13,17]];
function P(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true}
function block(p,g){let a=[p];for(let v of g)a.push(a.at(-1)+2*v);let b=[];for(let x=p;x<=a.at(-1);x++)if(P(x))b.push(x);if(a.join()!=b.join())throw Error("consecutive");return a}
function triangle(g){let a=[g];while(g.length>1){g=g.slice(1).map((v,i)=>Math.abs(v-g[i]));a.push(g)}return a}
for(let [Q,p,q,g,h,u,v] of cases){
 const a=block(p,g),b=block(q,h),A=triangle(g),B=triangle(h),S=g=>g.slice(1).map((v,i)=>v+g[i]);
 if(S(g).join()!=S(h).join() || a.map(x=>x%Q).join()!=b.map(x=>x%Q).join())throw Error("marks");
 if(A.at(-1)[0]!=u||B.at(-1)[0]!=v)throw Error("apex");
 if(A.slice(1).flat().map(x=>x%2).join()!=B.slice(1).flat().map(x=>x%2).join())throw Error("parity");
 let ds=[];for(let d=1-Math.min(...g.filter((_,i)=>!(i%2)));d<=Math.min(...g.filter((_,i)=>i%2))-1;d++)if(d%(Q/2)==0)ds.push(d);
 if(ds.length!=2||!ds.includes(0)||!ds.includes(h[0]-g[0]))throw Error("fiber");
}
```

Archive connections: [project11 ternary sum graph](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/research/project11-ternary-pencil-all-distinct-sum-fault-budgets.md) says the bipartite path retains an alternating kernel, and adding a same-shore sum creates an odd cycle; [four-point turnpike preorder atlas](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/01-canon/theorems/THM-3457-four-point-line-metric-turnpike-preorder-atlas.md) suggests retaining all affine comparison walls of the one-dimensional hidden mark; [angular clock homometric reconstruction](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/angular_clock_reconstructs_homometric_masks_20261210.md) suggests anchoring a particular coordinate rather than adding untranslated aggregate measurements. The examples are obstructions to a coarser-data proof, not counterexamples to Gilbreath's conjecture at the leading prime-2 wall.
