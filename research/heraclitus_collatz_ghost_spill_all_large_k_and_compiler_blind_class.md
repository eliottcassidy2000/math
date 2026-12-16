# One signed ghost compiles the first-spill inverse tree for all large exponents

This follows [the 20-step compiler and its lateral extension](https://github.com/eliottcassidy2000/math/blob/7e9e85f46b8f4c0056aa4efadc6f99c023496654/research/collatz-lateral-first-hit-joins-dyadic-ternary-compiler.md), [the negative 110 spill](https://github.com/eliottcassidy2000/math/blob/4f808f9a256f3ca4aa40ab2001879f295427b9b2/research/fermat-collatz-negative-110-cycle-first-spill-and-fresh-joins.md), and [the archived signed-six hinge](https://github.com/eliottcassidy2000/math/blob/b7daf83bacc9c26d4d93d3a4820b1434e38d2a79/05-knowledge/results/four_vertex_pentagon_quartet_atlas_20261206/SIGNED-SIX.md).

**Result.** For every k≥10 and every m≡1 mod 8, m>0, the first spill of x=8^k m−5 has **no fresh smaller rival of length at most 40**. This extends the earlier finite range 10≤k≤16 to the entire tail. The same menu gives the respective lower bounds **43, 47, 49** on the number of steps *excluded* for all k≥11, k≥12, k≥13. These are named-spill statements. A redesigned compiler can still find longer or other-target receipts.

## The extra ternary digits come from the actual signed cycle

In the positive shortcut, `110` multiplies x+5 by 9/8. Its virtual cycle has states −5,−7,−10, returning to −5. The archive's ordered offsets (−7,−1,5) are not those orbit states: reindexing the offset by ±6 changes the *input* by ±2 for a single numerator, picking out respectively the anchors 3→1,5→7,7→5 in the negative-sign magnitude map. In the new argument the unit −1 remains a different fixed component. It is the actual shifted coordinate x+5 and the phase just *after* the spill, not folding those three offsets together, that determines the correct virtual branch.

The first spill is z=(9^k m−5)/2. A fresh last edge must come from the odd parent h=3^(2k−1)m−2, distinct from the even parent on the marked track. Thus the relevant virtual root for the prior part of the rival is **−2**, not −5 or an aliquot value. A length-d inverse word with s odd inverse letters gives a real candidate
~~~
b = 2^d · 3^(2k−1−s) · m + v,
~~~
where v is the same inverse expression at −2. Each even inverse doubles the separation from the virtual arm, and each odd inverse spends one ternary digit. Until those digits run out, the actual odd-inverse legality is exactly the virtual legality. This converts an inverse frontier at infinitely many k and m into one finite tree.

For k≥11 there are at most 19 odd letters anywhere through the depth-39 virtual tree, strictly fewer than the at least 21 available. Every possible real branch is thus covered by the virtual replay. At k=10 there is exactly one virtual word at depth 38 which has already spent all 19 digits; its virtual value is −485. Its additional odd inverse is legal only when m≡1 mod 3 and gives (2^39 m−971)/3, which exceeds 8^10 m−5 for all m≥1. This accounts for the extra lane in the original k=10 replay. No other depth below 39 has exhausted the guard.

For each row the program tests that the coefficient of m in b−x is nonnegative and that b−x≥0 at m=1. The coefficient difference is c·9^k−8^k for fixed c>0. Once nonnegative at K, it increases thereafter since its next value equals nine times itself plus 8^k. This is why a single finite tree excludes rivals at all larger k, instead of another series of observations at fixed k. For longer budgets, compare the available 2K−1 digits to the greatest odd count *through the penultimate row*: equality can otherwise create a new real branch on the final row.

## An explicit blind class for the published 20-step compiler

The original [forward/reverse compiler through twenty](https://github.com/eliottcassidy2000/math/blob/9bfcc2dae97ba12b9599eb3de2b6a5a3f7776b03/research/collatz-bidirectional-receipt-compiler-through-twenty.md) and its [strict lateral extension](https://github.com/eliottcassidy2000/math/blob/7e9e85f46b8f4c0056aa4efadc6f99c023496654/research/collatz-lateral-first-hit-joins-dyadic-ternary-compiler.md) do not certify the family
~~~
n=8^k m−5,    k≥7,    m≡1 mod 8,    n≡0 mod 3 .
~~~
These are compatible congruences (the mod-three condition fixes one class of m). The first 20 shortcut steps lie inside the fast-pair ascent, so no forward drop occurs. No odd inverse can end at n divisible by three; doubling preserves divisibility by three and increases positive height, so the reverse menu does not help. For the lateral menu the allowed reverse odd count is at most the number already supplied by the forward arm. Thus legality is exactly the legality on the virtual negative cycle, with the appropriate marked phase −5, −7 or −10 at each prefix. The finite replay rules out every strictly contracting lateral word through step 20 in that permitted budget. This is a certificate about *what that compiler reads*: it does not assert that these integers fail to descend later, or that a different lateral compiler with a farther meeting or new ternary digits misses them.

The square-sum [8 and 9 observers](https://github.com/eliottcassidy2000/math/blob/2450c9a4ba91feb07265a15f709cacc68d77121d/research/square_sum_8_9_rule90_endpoint_observability_and_chord_20261214.md) give a useful diagnostic comparison: one extra coordinate is invisible to the reader at 9 in that graph. Here 8 is the dyadic payment and 9 the ternary credit, not the two endpoints of that graph. The lost coordinate is the first unpaid ternary digit, made explicit by the unique extra lane at k=10.

## Exact replay

~~~js
const assert=(x,m)=>{if(!x)throw m};
let Q=[[-2n,0,0n]];
const plan=[[10,39],[11,42],[12,46],[13,48]];
for(let d=0;d<=48;d++){
 const F=2n**BigInt(d);
 for(const [K,D] of plan)if(d<=D){
  const guard=2*K-1;
  for(const [v,s] of Q){
   assert(s<=guard,[K,d,s]);
   if(K>=11&&d<D)assert(s<guard,[K,d,"exhausted"]);
   const C=F*3n**BigInt(guard-s)-8n**BigInt(K);
   assert(C>=0n&&C+v+5n>=0n,[K,d,s,String(v)]);
  }
 }
 if(d<38)assert(Q.every(x=>x[1]<19),"early exhaustion");
 if(d===38){const a=Q.filter(x=>x[1]===19);
  assert(a.length===1&&a[0][0]===-485n,"extra branch");
  assert(2n**39n-3n*8n**10n>956n,"extra branch height");
 }
 if(d===39)assert(Q.length===57678,"virtual census");
 if(d===48)break;
 const R=[];
 for(const [v,s,w] of Q){
  R.push([2n*v,s,w*2n]);
  if((2n*v-1n)%3n===0n)R.push([(2n*v-1n)/3n,s+1,w*2n+1n]);
 }
 Q=R;
}
for(let i=1;i<=20;i++){
 const s=2*Math.floor(i/3)+Math.min(i%3,2),z=[-5n,-7n,-10n][i%3],D=2n**BigInt(i);
 function dfs(y,j,u){
  assert(3n**BigInt(s-u)*2n**BigInt(j)>=D,[i,j,u]);
  if(j+1>=i)return;
  const rem=Math.min(i-1-j,s-u);
  if(3n**BigInt(s-u-rem)*2n**BigInt(j+rem)>=D)return;
  dfs(2n*y,j+1,u);
  if(u<s&&(2n*y-1n)%3n===0n)dfs((2n*y-1n)/3n,j+1,u+1);
 }
 dfs(z,0,0);
}
~~~

The finite-spill estimates above have since been strengthened by [the parallel 52-shortcut bound and exact opening table](https://github.com/eliottcassidy2000/math/blob/52199e977256a04b91c4c0680ffeddd28100a443/research/littlewood-collatz-first-spill-exact-fresh-rival-lengths.md) and [the independent stable-shadow replay](https://github.com/eliottcassidy2000/abstract-structures/blob/882aef47481bb01c90f2dc45a6411b8c7f7d96ab/concepts/guarded-computation/collatz-nine-eight-spill-stable-reverse-tree-and-aliquot.md). The separate compiler-blind congruence class and the single extra lane at k=10 are included here to explain what this particular reduction sees.
