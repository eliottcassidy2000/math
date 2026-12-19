# First cooling has a sharp residue cap and a linear named-read cost

**Proved for synthetic positive half-gap tapes.** Fix a modulus (m\ge2). Given the full coordinatewise residues, labeled hot mask (x_i\ge2), old height histogram, maximum and last entry, the first old hot site that cools on one prescribed append can still require arbitrarily many named height reads. The smallest possible old-front cap for any such ambiguity is exactly (m+2).

This amplifies [Hardy's single-comparison witness](https://github.com/eliottcassidy2000/math/blob/d532a3906adbe6b6664485d30ebca8f353c6f126/research/hardy-gilbreath-one-site-mod4-cooling-alias.md) and uses the [named-vs-pooled trace distinction](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/exact-vs-noisy-traces). The earlier [transfer-map coding result](https://github.com/eliottcassidy2000/math/blob/ca0445b292372efd35992a9baee402487df36fce/research/gilbreath-wall-full-transfer-coding-threshold-six.md) varies the incoming height to read different packets; here **all boards use one fixed append** and the output is first cooling, not the terminal transfer.

Set H=m+2. Start the scalar walk at H and concatenate r independent blocks, followed by the fixed suffix (H,1). The two block types are

```
0: (2,H,1,1,H) -> (m,2,1,0,H)
1: (H,2,1,1,H) -> (0,2,1,0,H).
```

The right side lists successive outputs of y <- |y−x|. Outputs 1 and 0 at the old unit cells do not count: a cooling site is required to be hot in the old front. Thus exactly the type-1 blocks cool a hot site, at their first coordinate. Both blocks leave height H for the next block; the H of the suffix is the final sentinel hit. The two tapes differ only by swaps of congruent hot values. The summaries are fixed across all 2^r boards. Every positive front is attainable from positive integer half-gaps by iterating backward: for a prescribed appended front x, choose gap x[0] and old entries x[i]+x[i+1]. Their differences against x[i] are x[i+1]. This inverse need not keep gaps small or prime-realizable.

With cap at most m+1, each hot height lies in an interval of diameter at most m−1, so the residue and hot mark identify it uniquely; 0 and 1 are also distinct modulo m. This proves cap sharpness. A shorter length 3r+2 variant replaces (1,1,H) by the single reset H+2; the total cap then rises to m+4. In either version the fixed suffix has old last entry 1 and new last entry 1.

## Exact named-read budgets on the displayed family

Only the first two sites of each block are informative; reading either reveals that block's type. Even detecting whether first cooling is strictly before the sentinel is an OR of r independent bits. The all-type-0 board requires at least one read per block, since flipping an unread block changes the answer. Scanning one named coordinate per block is sufficient for the precise first site, giving r fixed or adaptive reads in the worst case. With one flagged erasure and no physical reread, the fixed-bank optimum is 2r (both coordinates per block); the adaptive optimum is r+1 (one per block, take its partner only on erasure, and the lower bound erases the first useful experiment on the all-zero branch). With one arbitrary lie and no reread, even querying every named coordinate cannot always decide: the all-zero board and a singleton-switched board differ at only two sites, and their radius-one answer balls meet. These budgets are for the exhibited family, not upper bounds on general fronts.

## Exact replay

```js
let count=0;
for(let m=2;m<=33;m++)for(let r=1;r<=9;r++)for(let w=0;w<2**r;w++){
 const H=m+2, b=Array.from({length:r},(_,i)=>w>>i&1?[H,2,1,1,H]:[2,H,1,1,H]).flat().concat(H,1);
 let h=H, hits=[];
 b.forEach((x,i)=>{h=Math.abs(h-x);if(x>=2&&h<=1)hits.push(i);
   if(i<5*r && i%5===4 && h!==H)throw Error("reset");});
 const want=Array.from({length:r},(_,i)=>i).filter(i=>w>>i&1).map(i=>5*i).concat(5*r);
 if(String(hits)!==String(want)||Math.max(...b)!==H||h!==1)throw Error("hit");
 count++;
}
if(count!==32704)throw Error(count);
```

The actual consecutive-prime question is whether its reachable fronts rule out simultaneous independent switches of this sort. This construction neither tests the untouched prime-2 wall nor bounds prime gaps or runs.
