# One shared boundary state, in both directions

The fixed [winning (32,32) Collatz pair](https://github.com/eliottcassidy2000/math/blob/f671ad9c63b6ff282cf53762a8ed17bcca8d123e/research/collatz-sharp-paired-square-join-horizon-32.md) allows an exact dyadic suffix filter at the two first-block landings 4 and 5. Conversely, the exact progression pieces used by that filter give a way to eliminate the two extremes of a Gilbreath cone without scanning every input and without discarding the shared mod-3/mod-5 phase. Neither implication proves a global conjecture.

## Gilbreath to Collatz: optimize *over the same suffix that passes the square test*

The [shared-inner-input Gilbreath bound](https://github.com/eliottcassidy2000/math/blob/4a183928b3f33686d4ddc989a4650a94849884ec/research/gilbreath-four-five-input-parity-box-actual-wall-199999.md) holds the middle fixed before optimizing the extremes. Transfer that rule to the reverse word: hold the current residue fixed and optimize the height only over suffixes that pass the terminal square residue condition.

Write an inverse symbol 0 as z↦2z and 1 as z↦(2z−1)/3. Temporarily allow both over the 2-adic integers; this relaxes the 3-integrality requirement. At landings 4 and 5, the actual landing value is y≡−d modulo 2^b for b≤16, where d=7 and 10 respectively, because B is divisible by 2^(3k), k≥7. So accept a terminal residue u iff u−d is a square modulo 2^b. Given current residue u and n remaining symbols, keep the lexicographically greatest pair (h,C) among accepted words, where the resulting value is (2^n z−C)/3^h. The empty word is admitted only at an accepting terminal state. From a child's optimal pair (h,C), prepending 0 gives (h,C) and prepending 1 gives (h+1,2^(n−1)+3C). Tabulation costs O(n·2^b) arithmetic operations.

This yields a safe height veto for the fixed winning pair. For actual positive prefixes the known huge seed makes z>3^n throughout the stated lengths. There each candidate offset C/3^h is between 0 and 2^n: expand C as a sum of weighted 3-powers along the word. One extra odd inverse decreases the slope by at least 2^(n+1)/3^n, outweighing every offset for such z. At the same number of odd inverses, maximizing C minimizes the height exactly. Thus the resulting lower bound is not the height of a different word than the one that passes the dyadic test. Any ternary or common-Pell test still comes after it.

Given any starting residue, the map from b-symbol words to final residues modulo 2^b is a bijection: output parity determines the last symbol, and its inverse then gives a unique previous residue modulo 2^(b−1). In particular the terminal square condition retains exactly (2^b+8)/6 suffixes for positive even b, or (2^b+10)/6 for odd b (count even valuations and odd square units, including zero). The weighting of those words is different at the two landings. At nine bits:
- Landing 4 requires at least **two** even inverses in the suffix. Only `111101011` attains two.
- Landing 5 requires at least **one**. Only `111111011` attains one.

These sharp minima persist at every larger precision up to the available b≤16, and for the limiting dyadic targets −7 and −10. A larger suffix must end in one of the nine-bit minimizers, and to keep the minimum it must prepend only odd inverses. To check attainability use the odd inverse's fixed point −1. Starting there, the tails `01011` and `011` give raw sums −244/27 and −103/9, respectively. The first has valuation two and odd unit 1 modulo 8, the second is an odd unit 1 modulo 8. The initial odd symbols already erase the starting value past the precision needed to recognize the resulting squareclass. These are realizable *dyadic suffixes*, not claimed positive integer joins.

## Collatz back to Gilbreath: eliminate extremes without filling residue holes

Fix the interior of a short cone and one compatible starting wheel phase, as in the [joint mod-3/mod-5 finite wedge certificate](https://github.com/eliottcassidy2000/math/blob/77bd18b5a62c1e2f430ad6db2742d9a893c99d5c/research/gilbreath-shared-phase-single-patch-finite-wedge-999983.md). Each extreme then travels by itself along a sequence of folds x↦|x−c|. For an input progression of common step m, split at c and reflect the lower piece. Each piece is again a progression of step m. Keep the sorted disjoint intervals **within each residue class**, merging only when there is no gap of size greater than m. This propagates exact sets and takes O(2^s) pieces per initial progression after s folds, independently of its numerical length. At the final shared middle c, compute the nearest and farthest distances in each union by rounding to each progression. The exact maximum of the absolute difference of the two independent distances is the max of far-minus-near in both orientations. If joint phase restricts the endpoint residue pair, maximize only over its compatible pairs.

Unlike a parity interval, a mod-m class can develop real holes. In the synthetic five-input cone (a,2,11,15,34) with a in {1,4,7,10,13}, the first two extreme folds produce {1,2,4,7,8}; the class 2 mod 3 contains 2 and 8 but not 5. The next middle is 5, and the right-hand distance is 10. The exact depth-four maximum is 9, while filling the missing 5 gives a false maximum of 10. Thus the number of residue classes alone is not an exact image representation. This is an endpoint-elimination rule and a synthetic check, not an extension of the finite prime verification.

## Replay

```js

const mod=(x,m)=>(x%m+m)%m;
function convexPieces(A,t,m) {
 const R=[];
 for(const [a,b] of A){
  const lo=Math.min(b,a+m*Math.floor((t-a)/m));
  if(lo>=a)R.push([t-lo,t-a]);
  const hi=Math.max(a,a+m*Math.ceil((t-a)/m));
  if(hi<=b)R.push([hi-t,b-t]);
 }
 R.sort((u,v)=>u[0]%m-v[0]%m||u[0]-v[0]);
 const out=[];for(const [a,b] of R){
  const z=out.at(-1);
  if(z&&a%m===z[0]%m&&a<=z[1]+m)z[1]=Math.max(z[1],b);else out.push([a,b]);
 }
 return out;
}
function expand(A,m){return [...new Set(A.flatMap(([a,b])=>Array.from({length:(b-a)/m+1},(_,i)=>a+i*m)))].sort((a,b)=>a-b);}
let geo=0;
for(let m=1;m<=6;m++)for(let a=0;a<3;a++)for(let n=1;n<=6;n++)
for(let b=0;b<=8;b++)for(let c=0;c<=8;c++)for(let d=0;d<=8;d++){
 let R=[[a,a+m*(n-1)]],states=expand(R,m);
 for(const t of [b,c,d]){R=convexPieces(R,t,m);states=[...new Set(states.map(x=>Math.abs(x-t)))].sort((a,b)=>a-b);}
 if(expand(R,m).join()!==states.join())throw Error("extreme");geo++;
}
const fixture=[1,4,7,10,13].map(a=>{let A=[a,2,11,15,34];for(let i=0;i<4;i++)A=A.slice(1).map((x,j)=>Math.abs(x-A[j]));return A[0];});
if(Math.max(...fixture)!==9 || Math.abs(10-Math.abs(5-5))!==10)throw Error("hole");
let checks=0,banks=[];
for(const d of [7,10])for(let b=3;b<=9;b++){
 const M=1<<b,I=(2*M+1)%3===0?(2*M+1)/3:(M+1)/3;
 const step=(u,o)=>mod(o?(2*u-1)*I:2*u,M),sq=new Set(Array.from({length:M},(_,x)=>x*x%M));
 const is=(u)=>sq.has(mod(u-d,M)), W=[];
 for(let i=0;i<M;i++){
   const s=i.toString(2).padStart(b,"0");let u=0;
   for(const x of s)u=step(u,Number(x));
   if(is(u))W.push(s);
 }
 if(W.length!==(M+(b%2?10:8))/6)throw Error("square count");
 if(b===9){
  const cap=d===7?2:1, got=W.filter(s=>s.split("0").length-1<=cap);
  if(got.join()!==(d===7?"111101011":"111111011"))throw Error(got);
  banks.push([d,got[0]]);
 }
 if(b>7)continue;
 let old=Array.from({length:M},(_,u)=>is(u)?[0,0]:[-1,0]);
 for(let n=1;n<=8;n++){
  const F=(x,y)=>x[0]>y[0]||x[0]===y[0]&&x[1]>=y[1]?x:y;
  const T=Array.from({length:M},(_,u)=>{
   const z=old[step(u,0)],w=old[step(u,1)];return F(z,w[0]<0?[-1,0]:[1+w[0],2**(n-1)+3*w[1]]);
  });
  for(let u=0;u<M;u++){
   let best=[-1,0];for(let w=0;w<2**n;w++){
    let v=u,h=0,c=0;
    for(let j=n-1;j>=0;j--){const o=w>>j&1;v=step(v,o);c=2*c+o*3**h;h+=o;}
    if(is(v))best=F(best,[h,c]);
   }
   if(best.join()!==T[u].join())throw Error("suffix");
   checks++;
  }
  old=T;
 }
}
console.log({geo,checks,banks});

```
