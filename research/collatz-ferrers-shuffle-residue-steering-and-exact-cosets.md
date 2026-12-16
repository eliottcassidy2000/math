# Ferrers shuffles cut exact-cost steering from 80 to 22 packets

The [paired steering theorem](https://github.com/eliottcassidy2000/math/blob/db104e3f7835cbbfb4170ae903f0dcb48b80a77a/research/collatz-balanced-packet-steering-and-growing-mark-dimension.md) restricts each consecutive pair to 12 or 21. That pairs the counts early, but the affine slope and cost need only the **total** counts. Allowing all fixed-count shuffles reduces the exact joint 41·641 horizon from **80 to 22 packets**, and from 120 to **33 shortcuts** at equal counts. Allowing unequal but fixed counts saves two more shortcuts; **31** is exact in the two-delay homogeneous-count model.

## Exact support and two different optima

For a word of t odd inverse packets with r delays equal to two and the rest equal to one, writing F_a(x)=(2^a x+1)/3, the multiplier is 2^(t+r)/3^t. Cost is t+r. Thus every start sees a translate of the support computed from zero, with constant translation determined by the same counts. No averaging across costs or choosing a different source for a given target is necessary in the residue board.

The exact support recurrence is S_(0,0)={0}, all other infeasible sets empty, and
```
S_(t+1,r) = F_1(S_(t,r)) ∪ F_2(S_(t,r−1)).
```
The least balanced *half-length* on the published board list becomes:
```
M                 7  11  19  41  121  209  361  641  14801  26281  410881
consecutive pair  3   4   5   7   10    9   11   18     18     40      25
whole shuffle     3   3   5   5    6    6    7    8     10     11      13
```
At 41·641, the balanced length 20 has support 26,015, missing 266 residues; length 22 is full. With t=22, any r=9,…,14 works; no t≤21 or total cost below 31 gives a full homogeneous-count class. At 641 the two objectives genuinely differ: the shortest t is 15 (least r=7, cost 22), but t=16,r=5 reduces the cost to 21. At 19·41² (M=410881), t=26,r=11 has least cost 37 in this model. These are optima within the stated alphabet and homogeneous counts, not among all possible steering methods.

The [weighted Ferrers carry](https://github.com/eliottcassidy2000/math/blob/3b121497b61bbb7b23d0a1a1071c78e92b65519c/research/collatz-marked-ferrers-wedge-carry-and-descent-certificates.md) is the structural source: an adjacent unlike swap changes a local carry but not the final slope. Here the whole staircase is allowed, rather than keeping a separator after every two events. Appending either fixed pair embeds S_(2L,L) by two translates differing by the unit 2/9. So the balanced supports strictly grow until full: equality of sizes before fullness would make the earlier set invariant under translation by a generator.

## Exact obstruction for two other delays

For fixed distinct delays a,b and any fixed counts, every shuffle ends in the **same coset modulo g=gcd(M,2^|a−b|−1)**. Indeed two orderings are connected by adjacent swaps; a swap changes the two-letter carry by (2^b−2^a)/9, and the later multiplier is a unit modulo M. For balanced counts this is the **only eventual obstruction**. Restrict to paired words ab and ba and subtract the chosen reference endpoint. Divide the variable carry by g and work modulo M/g: its two choices now differ by a unit. Their common multiplier is 2^(a+b)/9. The Fourier proof for 8/9 applies verbatim after changing the escape threshold to 1/(9+2^(a+b)): if centered representatives stay below that fraction of M/g, the congruence 9r_(j+1)=2^(a+b)r_j is an integer equality, forcing divisibility by successive powers of nine. Thus O_(a,b)(log²(2M/g)) pairs cover the entire reference coset, at one exact length, and prepending a common pair preserves full coset coverage at all greater lengths. In particular delays 1 and 4 cannot steer through the mod-7 component, no matter how the 41 and 641 phases are arranged. This is the same Mersenne obstruction as the [dyadic-gear seam](https://github.com/eliottcassidy2000/math/blob/e7a292027aedbba20dd5bf69e48fbed0a0bdff04/research/collatz-aliquot-mersenne-receipts-and-dyadic-mod19-seam-layers.md), here as an exact affine carry coset.

## Arithmetic guard and replay

Each finite residue word is an **offline** steering instruction. Given its exact inverse composition, the initial ternary residue modulo 3^t making it integral is unique because its numerator's source coefficient is a power of two. That final divisibility also forces every prefix integral. One extra initial ternary digit can choose any terminal unit class since the induced coefficient is invertible mod 3. This preserves a path-selected mark, not a policy for the fixed integer −2.

```js
function run(M,maxT){
 const iv=(M%3===1?2*M+1:M+1)/3;
 const F=[new Int32Array(M),new Int32Array(M)];
 for(let x=0;x<M;x++){F[0][x]=(2*x+1)*iv%M;F[1][x]=(4*x+1)*iv%M;}
 let A=[new Uint8Array(M)],first=null,best=null,L=null;
 A[0][0]=1;
 const balanced=[];
 for(let t=1;t<=maxT;t++){
  const B=Array.from({length:t+1},()=>new Uint8Array(M)),N=new Int32Array(t+1);
  for(let r=0;r<t;r++)for(let x=0;x<M;x++)if(A[r][x]){
   for(let j=0;j<2;j++){const y=F[j][x];if(!B[r+j][y]){B[r+j][y]=1;N[r+j]++;}}
  }
  A=B;
  for(let r=0;r<=t;r++)if(N[r]===M){
   if(first===null)first=[t,r,t+r];
   if(best===null||t+r<best[2])best=[t,r,t+r];
  }
  if(t%2===0){balanced.push(N[t/2]);if(L===null&&N[t/2]===M)L=t/2;}
  if(L!==null && best && t>=best[2]-1)break;
 }
 return {first,best,L,balanced};
}
const marks=[7,11,19,41,121,209,361,641,14801,26281,410881];
const out=marks.map(M=>run(M,40));
if(out.map(x=>x.L).join()!=="3,3,5,5,6,6,7,8,10,11,13")throw Error("balanced");
if(out[9].first.join()!=="22,9,31"||out[9].best.join()!=="22,9,31"||
   out[9].balanced[9]!==26015||out[7].best.join()!=="16,5,21"||
   out[10].best.join()!=="26,11,37")throw Error("weighted");
```
A shorter steering segment pays fewer packets inside the dimension construction; no claim is made that the asymptotic O(log² M) rate changes. The [guarded-computation register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md) keeps that exact-headroom question separate from the eventual support, and neither is a Collatz descent theorem.
