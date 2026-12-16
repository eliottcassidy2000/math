# A weighted tournament wedge for Collatz descent certificates

The [marked modular-table wedge](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/05-knowledge/results/micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md) assigns n the tables 4n±1 and recovers its shortcut half-step. The [two chronological staircases](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/05-knowledge/results/collatz_zero_padded_address_and_two_staircase_comparison_20261209.md) show what binary comparisons of growth omit. Here the old size label remains the source address, but the new tournament uses *events* as vertices and puts the missing integer carry on its cross-color chords.

## The weighted Ferrers wedge

Use shortcut steps O(n)=(3n+1)/2 and E(n)=n/2. For a binary word of length k with q O's and e E's, label the events O₁,…,O_q and E₁,…,E_e. In each color use the fixed order. Direct cross comparisons according to chronological order, and put a mark in cell (i,j) when Eⱼ precedes Oᵢ. The mark sets are exactly the Ferrers staircases: row i consists of j≤u_i, where 0≤u₁≤⋯≤u_q≤e. The unmarked tournament is always transitive; it forgets which choreography of the two rails occurred.

Assign the cell the product `3^(q−i)·2^(i−1) × 2^(j−1)`. If T^k(n)=(3^q n+C)/2^k, then
```
C = 3^q − 2^q + Σ_(marked (i,j)) 3^(q−i) 2^(i+j−2).
```
Indeed Oᵢ contributes 3^(q−i)2^(i−1+u_i). At u_i=0 the sum over i is 3^q−2^q, and each added cell is one increment of the inner geometric series. Swapping consecutive OH to HO changes exactly one marked chord and increases C by its cell weight (H here denotes the even halving, E). These weights are literal products, so the old signed/transpose table symmetry still applies to the two factors. If computed from residues rather than the factor labels, two coprime marked odd panels larger than twice both factors recover their product uniquely by CRT. Keeping only a seam color instead drops the magnitude.

The exact source cylinder is `n ≡ −C·(3^q)^−1 mod 2^k`: the usual parity-word bijection follows by induction, since the two lifts of a source through one more binary digit give opposite next parities. At height n the exact descent test is `(2^k−3^q)n > C`, with n also tied to that cylinder. For positive drift in the denominator, write n=r+2^k j with r the least positive representative. The difference between the two sides increases by (2^k−3^q)2^k per j, so a single threshold certifies the entire tail. To extend a word, retain its source congruence and compose the affine marks; do not select a new lift for a later subword. This respects the [earlier exact/coarse cylinder distinction and one-member bound](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/01-canon/theorems/THM-4512-coefficient-descent-classes-one-member.md) on odd-to-odd contractions.

## What a partial tournament can certify

Each answered cross comparison is a row lower bound u_i≥j or upper bound u_i≤j−1. Take prefix maxima of the lower bounds and suffix minima of the upper bounds. If the resulting lower envelope is at most the upper at every row, both envelopes are actual compatible shuffle words. Since cell weights are positive, they give the **exact smallest and largest carry** compatible with the answers. Thus a partial marked tournament can already prove a descent bound for every compatible formal word at height n once its largest carry lies below the threshold. One still has to check that the claimed source really follows a compatible word.

To recover the carry exactly, for any particular word the smallest noiseless certificate in these cross comparisons consists of **exactly its adjacent opposite-color pairs**. Reading those fixes the full chronological chain, with same-color order known for free. Omitting any one permits an adjacent swap changing no other comparison and changing the carry by a strictly positive weight. Thus the first datum lost by suppressing a single critical chord is an exact carry increment, not a vague change of shape.

## Triangle versus pentagon checks

Triangles suffice to validate consistency of the full comparison tournament: any nontransitive tournament contains a directed triangle. Testing only directed pentagons can miss a three-cycle with every other vertex placed above or below it. Neither test proves an arithmetic drop, and checks computed from a corrupted chord do not create a fresh read. In the [literal one-lie edge model](https://github.com/eliottcassidy2000/math/blob/25d426f99f22e3451ff5675dfc35d10dc71e8b82/research/physical-edge-one-lie-petersen-and-platonic-cut-budgets.md), C₃ and C₅ (degree-two Moore cycles) both have two-edge cuts; Petersen’s third independent contact improves fault detection. That belongs in a **separate sensor layer** protecting named arithmetic readings. Giving a chord three consistent derived checks, or choosing pentagonal faces, is not itself protection or descent.

The word 11101001 has slope 243/256, carry 347, and includes both n=7 and n=263. Its eight-step endpoints are **8 and 251**, respectively. Thus the same completed order comparisons, carry, and low-bit class do not decide endpoint descent until the integer lift is attached. The orbit of 7 had already gone below 7 before this endpoint; this is **not** a counterexample at the first coefficient crossing (cf. [Paradoxical behavior in Collatz sequences](https://www.sciencedirect.com/science/article/pii/S0012365X26001913)). The exact infinite proof target is now explicit: show that every positive source above 1 admits an eventually certifying marked prefix, not merely that every finite prefix admits such a tournament or that the tail rays have high density. That remains open.

```js
const eq=(a,b)=>a.join()===b.join();
function frame(W){
 let q=0,C=0n,B=1n,e=0;const u=[];
 for(const b of W){if(b){q++; C=3n*C+B;u.push(e);}else e++;B*=2n;}
 const base=3n**BigInt(q)-2n**BigInt(q);
 let Q=base;for(let i=0;i<q;i++)for(let j=0;j<u[i];j++)Q+=3n**BigInt(q-1-i)*2n**BigInt(i+j);
 if(Q!==C)throw Error("wedge");return {B,C,q,u};
}
function real(n,k){const w=[];for(let j=0;j<k;j++){const b=Number(n&1n);w.push(b);n=(b?3n*n+1n:n)/2n;}return [w,n];}
let count=0, corners=0;
for(let k=1;k<=12;k++)for(let n=1n;n<=1n<<BigInt(k);n++){
 const [w,f]=real(n,k),{B,C,q,u}=frame(w);
 const A=3n**BigInt(q),[w2,f2]=real(n+B,k);
 if(!eq(w,w2)||B*f!==A*n+C||f2-f!==A)throw Error("realizer");
 for(let j=0;j<k-1;j++)if(w[j]===1&&w[j+1]===0){
  const v=w.slice();v[j]=0;v[j+1]=1;const F=frame(v);
  const i=w.slice(0,j).reduce((s,c)=>s+c,0)+1;
  if(F.C-C!==3n**BigInt(q-i)*2n**BigInt(j)||F.u.filter((x,j)=>x!==u[j]).length!==1)throw Error("corner");
  corners++;
 }
 count++;
}
if(count!==8190||real(7n,8)[1]!==8n||real(263n,8)[1]!==251n)throw Error("witness");
console.log({count,corners});
```
