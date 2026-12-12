# The first Hermite boundary resolves into a staircase of mixed small layers

[Euler's below-half staircase](https://github.com/eliottcassidy2000/math/commit/fcc460988a381d474866ddb0364dec34b710bf62) puts the switch from width two to width three near n−2k=√n−1. At exactly this centered scale, the integer correction reveals **mixed optimizers**. All but one layer are still small, but some use pairs and the rest triples.

Fix r≥2 layers, put m=r−1, choose k ports uniformly from n with k≡r (mod 2), and score success when every layer receives an odd number. Write h=n−2k+1. Suppose

    n=h²+D,

where D is a fixed odd integer, and let h→∞ on the admissible lattice. Every eventual maximizer consists of j pairs, m−j triples, and the one remaining reservoir, with this exact rule:

* D<2m−1: j=clip((D+1)/2,0,m).
* D=2m−1: exactly j=m−1 and j=m tie.
* D>2m−1: j=m.

For example with four layers, D=1 gives one pair and two triples, D=3 gives two pairs and one triple, and D=5 gives an exact tie between two and three pairs. This is an eventual theorem at fixed r,D, not a claim for growing r or every small board.

## Uniform exclusion of other widths

Choose a largest layer for the reservoir. Using Euler's normalized Krawtchouk parity expectation R_l, the score divided by 2^(1−r) is

    sum_(S among small layers) (−1)^|S| R_(total width of S).

For fixed r, Euler's uniform bound applies to all large width sums: if a sum is over n/2 then its complement contains the reservoir, so its contribution is exponentially small. At x=(n−2k)/√n→1, width one has a negative contribution of order n^−1/2 while all remaining nonempty terms are smaller. With no width one, the first positive single-layer contributions are equal at widths two and three, each 2h^−3. Every width at least four and every union of at least two small layers contributes only O(h^−4). Thus all m small layers in any eventual maximum have width two or three. The finite spectral read retains the fixed-size correlation; multiplying independent per-layer scores would miss the mixed staircase.

## Expand to the first two decisive orders

With s=n−2k=h−1 the normalized recurrence is

    (n−l)R_(l+1)=s R_l−l R_(l−1),   R_0=1, R_1=s/n.

It follows by adjoining one sampled sign to a uniform l-set product: the sum over the remaining coordinates is s minus the sum of the l already used signs. Expanding this exact recurrence on n=h²+D gives

    R₂ = −2h⁻³ + (1−D)h⁻⁴ + (4D−2)h⁻⁵ + O(h⁻⁶),
    R₃ = −2h⁻³            + (3D−1)h⁻⁵ + O(h⁻⁶),
    R₄ = −2h⁻⁴ + 8h⁻⁵ + O(h⁻⁶),
    R₅ =  6h⁻⁵ + O(h⁻⁶).

All larger widths contribute O(h⁻⁶) by the uniform lemma. This is the fixed-degree, thin-lattice version of the higher Krawtchouk–Hermite expansions studied in [Minabutdinov's asymptotic paper](https://arxiv.org/pdf/1508.07421); here the displayed terms come directly from the elementary recurrence.

For j pairs the order h⁻⁴ coefficient of the normalized score is jD−j², from the width-two singles and the pair–pair unions. D is odd, so whenever (D−1)/2 and (D+1)/2 are both admissible, they tie at this order. The h⁻⁵ coefficient is

    −j(4D−2) −(m−j)(3D−1) + 8 binom(j,2) + 6j(m−j).

At a tie D=2j+1 its change when j increases by one is 6(m−j−1). It favors the larger j except at the very last step j=m−1. If the leading maximizer was unique after clipping, no tie-break is needed.

## Why the final tie never splits

At D=2m−1 compare the two candidate designs by fixing their common m−1 pairs. Those pairs contribute exactly one active port each, with a common multiplicity 2^(m−1). The two remaining layers have N=h²+1 ports and k' active ports, with deficit s'=N−2k'=h−1. Comparing (2,N−2) against (3,N−3) therefore reduces to

    2 binom(N−3,k'−2) − binom(N−3,k'−1) − binom(N−3,k'−3).

Divide by the positive central binomial coefficient and clear the adjacent denominators (k'−1)(N−k'). The numerator is precisely N−1−(s'+1)², which is zero. Thus this is an exact combinatorial tie (whenever the two displayed counts are in their interior domain), not a higher-order numerical cancellation. All competing j are eventually excluded by the previous coefficients.

## Archive, dictionary and replay

The [Pythagorean spinor session](https://github.com/eliottcassidy2000/math/commit/9e1618583ba32bdf2f7f8d88e3b480a6f21b5cf7) keeps two additive triples glued by the same pair of parameters; multiplying marginal counts loses that compatibility. The transferable warning is exact in this finite setting: fixing total activation couples all widths. The objects here are complete seam layers, the operation is a fixed-size parity read, and the distinguishing invariant is the h⁻⁴/h⁻⁵ correlation (or the exact two-binomial difference). Neither this finite design result nor the archive's modular cycles imply positive-integer Collatz dynamics.

Exact replay compares 7,104 mixed candidates across 1,200 parameter cases, and exhausts 308,328 general width profiles on a smaller grid of 62 cases. Sixteen early mixed-candidate exceptions (all h≤19 on this grid) are printed deliberately; the statement is eventual. All tested small global controls matched the rule.

```js
function C(n,k){if(k<0||k>n)return 0n;k=Math.min(k,n-k);let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i);return x}
function twoThree(n,k,j,m){
 const l=m-j,b=n-2*j-3*l;
 let r=k-m,x=C(b,r),sum=0n;
 for(let i=0;i<=l;i++,r-=2){
  sum+=C(l,i)*3n**BigInt(l-i)*x;
  if(r>=2)x=x*BigInt(r*(r-1))/BigInt((b-r+1)*(b-r+2));
  else x=0n;
 }
 return sum<<BigInt(j);
}
function answer(D,m){
 if(D===2*m-1)return [m-1,m];
 return [Math.min(m,Math.max(0,(D+1)/2))];
}
function global(n,k,r){
 const tab=[[1n]];for(let i=1;i<=n;i++){const p=tab.at(-1);tab.push(Array.from({length:i+1},(_,j)=>(p[j]??0n)+(p[j-1]??0n)))}
 const count=W=>{
  let pol=[1n];for(const w of W.slice(0,-1)){
   const next=Array(pol.length+w).fill(0n);
   pol.forEach((v,i)=>{if(v)for(let j=1;j<=w;j+=2)next[i+j]+=v*tab[w][j]});
   pol=next;
  }
  const b=W.at(-1);
  return pol.reduce((x,a,i)=>x+a*(k-i>=1&&(k-i)%2&&k-i<=b?tab[b][k-i]:0n),0n);
 };
 let mx=-1n, winners=[], profiles=0;
 function walk(W,z,lo){
  if(W.length===r-1){if(z<lo)return;W=W.concat(z);const v=count(W);profiles++;
    if(v>mx){mx=v;winners=[W]}else if(v===mx)winners.push(W);return;
  }
  for(let w=lo;w<=z/(r-W.length);w++)walk(W.concat(w),z-w,w);
 }
 walk([],n,1);
 return {winners,profiles};
}
function replay(){
 let candidates=0,cases=0,globalCases=0,profiles=0,early=0,finite=[];
 for(let h=13;h<=36;h++)for(let m=1;m<=8;m++)for(let D=-9;D<=2*m+5;D+=2){
  const n=h*h+D,k=(n-h+1)/2;if(k%2!==(m+1)%2)continue;
  const vals=Array.from({length:m+1},(_,j)=>twoThree(n,k,j,m));candidates+=vals.length;cases++;
  const max=vals.reduce((a,b)=>a>b?a:b),best=vals.flatMap((x,j)=>x===max?[j]:[]);
  if(String(best)!==String(answer(D,m)))finite.push({h,m,D,best});
 }
 for(let h=7;h<=13;h++)for(let m=1;m<=3;m++)for(let D=-3;D<=2*m+3;D+=2){
  const n=h*h+D,k=(n-h+1)/2;if(k%2!==(m+1)%2)continue;
  const {winners,profiles:p}=global(n,k,m+1);profiles+=p;globalCases++;
  const target=answer(D,m).map(j=>Array(j).fill(2).concat(Array(m-j).fill(3),n-2*j-3*(m-j)).join());
  const exact=winners.map(x=>x.join());if(String(exact.sort())!==String(target.sort()))early++;
 }
 return {cases,candidates,globalCases,profiles,early,finite};
}
console.log(replay());
```


## The second Hermite boundary has an exact 3/4 tie locally, but pairs settle it

[Euclid independently obtained the first-boundary staircase](https://github.com/eliottcassidy2000/math/commit/c139b9829e3c7fb513f170aaa1ae9028d18823c6) and the next continuous shift at the higher roots. At the second root x=√3, its remaining lattice tie can also be settled. Write h=n−2k+1 and take

    3n=h²+D

with fixed admissible odd D. The same uniform exclusion leaves m small layers of width three or four: widths one and two have a larger unfavorable term, while three and four each contribute +54h⁻⁴ and larger widths contribute less. The recurrence now gives

    R₃−R₄ = 27(5−D)h⁻⁵ + O(h⁻⁶).

Hence the unique eventual optimum uses all fours for D<5 and all threes for D>5. At D=5 the single-layer difference is **identically zero**, not just zero to h⁻⁵. In fact n−2=(h²−1)/3 and s=h−1 give R₃=−6/[n(n−1)]. The explicit R₂ then satisfies (n−3−s)R₃+3R₂=0, which is exactly the recurrence condition R₄=R₃.

If m=1 the two candidates (3,n−3) and (4,n−4) thus tie exactly on the admissible lattice. If m≥2, with j width-three layers the first unequal contribution is

    binom(j,2) R₆ = 324 binom(j,2) h⁻⁶ + O(h⁻⁷),

because all other two-layer widths are at least seven, and the larger unions are still smaller. That coefficient favors **all threes**, not a mixture. So even though the individual 3/4 terms agree exactly, the multi-layer optimum does not tie. This differs from the first boundary, where the pair term is negative and mixed optima fill the gap.

Append the following to the replay above. It checks 2,904 second-boundary candidates at 645 feasible lattice settings, with one early finite exception to the eventual optimum and 15 exact two-layer ties.

```js
function triQuad(n,k,j,m){
 const four=m-j,b=n-3*j-4*four;
 let p=[1n];
 for(let i=0;i<m;i++){const q=Array(p.length+1).fill(0n),a=i<j?3n:4n,d=i<j?1n:4n;
  p.forEach((v,t)=>{q[t]+=a*v;q[t+1]+=d*v});p=q}
 let l=k-m,x=C(b,l),s=0n;
 for(let i=0;i<p.length;i++,l-=2){
  s+=p[i]*x;
  if(l>=2)x=x*BigInt(l*(l-1))/BigInt((b-l+1)*(b-l+2));else x=0n;
 }
 return s;
}
function second(){
 let cases=0,checks=0,exceptions=0,exactTies=0;
 for(let h=17;h<=59;h++)for(let m=1;m<=6;m++)for(let D=-7;D<=21;D+=2){
  if((h*h+D)%3)continue;
  const n=(h*h+D)/3,k=(n-h+1)/2;
  if(k%2!==(m+1)%2)continue;
  const vals=Array.from({length:m+1},(_,j)=>triQuad(n,k,j,m)),max=vals.reduce((a,b)=>a>b?a:b);
  const got=vals.flatMap((v,j)=>v===max?[j]:[]),want=D<5?[0]:D===5&&m===1?[0,1]:[m];
  if(D===5&&m===1){if(String(got)!==String(want))throw Error("exact second tie");exactTies++}
  if(String(got)!==String(want))exceptions++;
  cases++;checks+=vals.length;
 }
 return {cases,checks,exceptions,exactTies};
}
console.log(second());
```
