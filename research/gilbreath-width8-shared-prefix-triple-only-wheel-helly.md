# A sharp one-wheel triple obstruction on one width-eight prefix

This answers the [seminar question about pairwise versus triple continuation](https://app.slack.com/archives/C0CR5PHT4LR/p1797445532866709) in the [mixed-mask first-hit model](https://github.com/eliottcassidy2000/math/blob/20881af7cd8963630150a9b01d18cf24f0ce8e5d/research/gilbreath-mixed-pascal-mask-common-first-hit-admissible.md). Keep the fixed two-block source letters 1,5 with alternating then full masks, a unit filler modulo 3, and a common left mark. Choose three alternative *third* blocks on the same prefix, not three successive blocks. At each alternative, require the strict local first hit on the common second-to-third seam. Every pair must be jointly admissible at all prime wheels, while the union of the three may fail one wheel.

**The least obstruction prime is 11.** At that prime the exact least possible largest gap is **13,510**. The unique filler and scale at this optimum are C=560 and K=350; the two optimal sets of third letters are (14,16,37) and (14,23,37). If all three third masks must be alternating, the sharp maximum gap rises to **29,260**, with the same C,K and the unique triple (37,46,82).

## One physical prefix and three distinct pairwise holes

At C=560, K=350 the common first block is four (910,560) pairs and the middle block is eight 2310s. For the first optimum the third alternatives are:
- letter 14: eight 5460s;
- letter 16: four (6160,560) pairs;
- letter 37: four (13510,560) pairs.

At the 11 wheel the omitted offset residues of the prefix together with each alternative are {2,9}, {1,9}, and {1,2,5}, respectively. Pair intersections are the singletons 9,2,1, all in the *same* absolute offset frame; their triple intersection is empty. Negating one such residue chooses the permitted starting class. The third letters 23,46,82 repeat the relevant omission sets as recorded in the replay. Every pair of alternatives is also jointly admissible at every other prime: check primes through 31; each pair contains at most 33 different addresses so no larger prime can fill. This is an admissibility obstruction, not a realization by consecutive primes.

## Why the prime and height searches are sharp

Modulo 3 the full mark is zero, the alternating mark is minus the filler, and every allowed block returns to the common seam. There is only one possible nontrivial residue pair, so every legal continuation shares the same hole. Modulo 2 both C,K are even. At p=5 the middle full gap F=C+5K must be zero, hence C=0. The first alternating block would hit all five classes from its five period endpoints unless K=0; then all alternatives are stationary there. At p=7, again F=0. If K=0 all gaps are zero; otherwise, normalize by K. The first alternating block then has offsets {0,1,3,4,5,6}, leaving only one hole on which an admissible alternative can depend. So no smaller prime can be a triple-only obstruction.

At p=11, the middle full block visits nine residues if F is nonzero; thus the allowable universe of holes has at most two elements. Pairwise-intersecting three subsets of a two-element universe always have common intersection. Therefore 11 divides F. Independently the earlier full-block argument forces 210|F, so F is a multiple of 2310. K must be a multiple of 10, a unit modulo 3, and nonzero modulo 11 (else the entire tape is stationary at 11). The first hit at the first seam gives F/8<K and positivity gives K<F/5. On the second seam a next mark A=F+(t−5)K must be strictly greater than 2F. These inequalities bound every loop in the optimizing replay. The mod-3 gate makes a third letter congruent to 1 use an alternating mask and a third letter congruent to 2 use a full mask; a multiple of 3 is impossible.

There is no all-full triple-only obstruction at the 11 wheel. Any nonstationary full block omits a pair {−A,−2A} relative to the common seam. The graph of those pairs is the cycle of multiplying by 2 on the nonzero residues, with no triangles. Intersecting its pairs with the prefix’s omission set cannot create a triple of pairwise-intersecting pairs with no common point. A stationary full alternative adds no new restrictions.

## Exact replay

```js

const P=[2,3,5,7,11,13,17,19,23,29,31],b=8;
const md=(n,p)=>(n%p+p)%p;
function opts(F,K,H,altOnly){
 const C=F-5*K, pf=[];
 for(let p of P){
  let z=0,S=1;for(let j=0;j<2*b;j++){z=md(z+(j<b?(j%2?C:C+K):F),p);S|=1<<z;}
  const all=2**p-1;if(S===all)return [];
  pf.push([p,z,S,all]);
 }
 const o=[];
 for(let t=6+Math.floor(F/K);F+(t-5)*K<=H;t++)if(t%3&&(!altOnly||t%3===1)){
  let A=F+(t-5)*K,flags=[];
  for(let [p,z,S,all] of pf){
   for(let j=0;j<b;j++){z=md(z+(t%3===2||!(j&1)?A:C),p);S|=1<<z;}
   flags.push(all^S);
  }
  if(flags.every(Boolean))o.push([t,A,flags]);
 }
 return o;
}
function search(H,altOnly=false){
 let best=H,R=[],checked=0;
 for(let F=2310;2*F<best;F+=2310)for(let K=10*(Math.floor(F/80)+1);5*K<F;K+=10){
  if(K%3===0||K%11===0)continue;
  const o=opts(F,K,best,altOnly);if(o.length<3)continue;
  for(let i=0;i<o.length;i++)for(let j=i+1;j<o.length;j++){
   let A=o[i][2],B=o[j][2];if(!A.every((v,l)=>v&B[l]))continue;
   for(let k=j+1;k<o.length&&o[k][1]<=best;k++){
    let C=o[k][2];checked++;
    if((A[4]&B[4]&C[4])||!A.every((v,l)=>(v&C[l])&&(B[l]&C[l])))continue;
    let H=o[k][1];if(H<best){best=H;R=[];}
    R.push([F-5*K,K,F,...[o[i],o[j],o[k]].map(x=>x.slice(0,2)),...[A[4],B[4],C[4]]]);
   }
  }
 }
 return [best,R,checked];
}
const A=search(30000), B=search(30000,true);
if(JSON.stringify(A.slice(0,2))!=="[13510,[[560,350,2310,[14,5460],[16,6160],[37,13510],516,514,38],[560,350,2310,[14,5460],[23,8610],[37,13510],516,514,38]]]")throw Error(A);
if(JSON.stringify(B.slice(0,2))!=="[29260,[[560,350,2310,[37,13510],[46,16660],[82,29260],38,516,514]]]")throw Error(B);
console.log(A,B);

```
