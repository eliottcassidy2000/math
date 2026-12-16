# The width-64 palette: exact density frontier and a large terminal plateau

The [finite physical palette scan](https://github.com/eliottcassidy2000/math/blob/1ccff69fd5418b943b5cbb880e3be932117e9e44/research/gilbreath-width64-physical-wheel-palette-exact-five-through-ten.md) optimizes a small number of marked alternatives. Here the same width-64 model has an exact large-palette law. It allows independent starting residues, with common positive integer filler F and one common mark offset j in each eight-gap period.

Put Q=558516101711461766587 (the product of primes 11..61) and P=210Q=117288381359406970983270. If H(m) is the least possible largest gap for m distinct marked alternatives, then
```
H(m) = P       for (58/61)Q ≤ m ≤ Q;
H(m) = 210m    for m≥Q.
```
Thus one and the same physical height is optimal across 27468005002203037702 successive palette sizes. This is the *terminal* flat interval discovered here, not a classification of smaller plateaux.

## Local masks give an exact density formula

The short-prime rule in the [simultaneous wheel proof](https://github.com/eliottcassidy2000/math/blob/31572beca74d54235ed58847438fe13b5838089d/research/gilbreath-one-mark-simultaneous-wheel-physical-gap-height.md) forces F and every marked gap to be multiples of 210. Write F=210f and the marked gap as 210a. At primes 11≤p≤61, if p|f every a works (only nine period-boundary positions are possible). Otherwise normalize the filler to 1 and let c(p,j) count the marked gap residues surviving at offset j. The local set for a is the dilation by f of that normalized set. Hence with a fixed prime support S={p:p|f}, exactly
```
W(S,j)=∏_(p∈S) p · ∏_(p∉S)c(p,j)
```
of the Q residues for a survive simultaneously. CRT gives this product exactly, with no statistical independence assumption. Every support S occurs at its cheapest filler 210∏_(p∈S)p, and repeated factors cannot change these densities. The finite verifier calculates the full budget-density Pareto frontier: **17 steps**, consisting of the 15 initial-prime supports, plus {13} and {11,13,19}. This is a density frontier, not the small-cap palette frontier: translations within each CRT period still affect short intervals. For example with filler 570570, offsets 1 and 6 maximize full-period density although offsets 2 and 5 attain the earlier small-palette minimizers.

## Terminal plateau proof

For every proper support S the largest local survival fraction among the omitted primes is at most 58/61; the verifier checks that this is the strict overall maximum and occurs precisely at p=61, offsets 1..6. Thus W≤(58/61)Q, with equality only by omitting just 61 at those offsets. At equality the index a=Q is legal: its normalized mark is zero at 61 and eight repeats of seven unit fillers visit 57 residues. So over positive indices a≤Q−1 the optimum is exactly (58/61)Q−1. The filler P/61 and an internal mark realize it. All strict smaller densities lose at least one class automatically, since W is integral.

At budget P the full support becomes available and all Q indices through Q are legal. For larger palettes, a multiple of 210 is compulsory for every alternative, so 210m is necessary, and the same full-support filler with the first m multiples attains it. No prime greater than 65 needs testing since each block has only 65 vertices. There is no claim that the blocks occur as consecutive primes.

## Exact verifier
```js
const ps=[11,13,17,19,23,29,31,37,41,43,47,53,59,61];
const C=ps.map(p=>Array.from({length:8},(_,j)=>{
 let n=0;
 for(let a=0;a<p;a++){
  let x=0;const seen=new Set([0]);
  for(let i=0;i<64;i++){x=(x+(i%8===j?a:1))%p;seen.add(x);}
  if(seen.size<p)n++;
 }
 return n;
}));
const Q=ps.reduce((a,b)=>a*BigInt(b),1n), full=(1<<ps.length)-1;
const rows=[];
for(let S=0;S<=full;S++){
 let F=210n,best=-1n,js=[];
 for(let i=0;i<ps.length;i++)if(S>>i&1)F*=BigInt(ps[i]);
 for(let j=0;j<8;j++){
  let w=1n;
  for(let i=0;i<ps.length;i++)w*=BigInt(S>>i&1?ps[i]:C[i][j]);
  if(w>best){best=w;js=[];}if(w===best)js.push(j);
 }
 if(S!==full){
  if(best>58n*Q/61n)throw Error("density ceiling");
  if(best===58n*Q/61n&&(S!==(full^(1<<13))||js.join()!=="1,2,3,4,5,6"))
   throw Error("unique equality support");
 }
 rows.push({F,best,js,S});
}
let m=-1n;
const front=rows.sort((a,b)=>a.F<b.F?-1:1).filter(r=>{
 if(r.best<=m)return false;m=r.best;return true;
});
const expected=new Set([2,11,...Array.from({length:15},(_,j)=>(1<<j)-1)]);
if(front.length!==17||front.some(r=>!expected.has(r.S)))throw Error("frontier");
console.log(front.map(({F,best,js})=>[String(F),String(best),js]));
```
