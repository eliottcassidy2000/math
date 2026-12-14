# The next five eighth levels, and a twin-prime sheet signature

Let the four smallest sheet primes be 2,3,5,r. Look only at minimum normalized costs of reduced denominator eight and at most r+95/8. The complete census up to reversing sign is

| Offset from r | 77/8 | 83/8 | 87/8 | 89/8 | 93/8 | 95/8 |
|---|---:|---:|---:|---:|---:|---:|
| Number of trades | 1 | 4 | 4 | 1 | 4 | 2 |

There is **one extra** trade at offset 93/8 if the bank contains r+2. No other later sheets affect this part of the spectrum. Thus the fifth occupied eighth level is a same-budget detector for an optional twin prime sheet. It does not say that r+2 must be included when it is prime, or imply an unrestricted book-gap result.

This extends the [first-eighth family theorem](https://github.com/eliottcassidy2000/math/blob/1f42ffdccc2a570ef4db251debd9ad64827517ec/research/mixed_prime_first_eighth_banks_minimum_two_three_five_erdos_20261214.md) and the [universal lowest eighth](https://github.com/eliottcassidy2000/math/blob/ad9e239ced7da548a23ff11646fcf3daaef1ec7e/research/mixed_prime_first_eighth_all_banks_133_over_8_20261214.md).

## Largest-sheet reduction and the exceptional early prime

Take K=r+95/8. A block contributing an eighth needs at least four high axes (exponent ≥2), because binary factors can be stripped and the reduced denominator on s remaining axes divides 2^(s−1). If its largest high prime is R, then R≥r. Every nontrivial prime-free index b≥2 is at least 7, so bR>K and only b=1 can contribute. A second block cannot accompany an eighth in the listed window: every such block costs ≥7, whereas the calculation places the first eighth only 18/8 below the cutoff.

As in the first-eighth proof, use the first and last R-slices X and B, with middle −X−B. The last slice is at exponent two since R²>K. The R-direction cost alone is L(X)+L(B), where L divides the absolute sum of each slice by 2 to the power of its dimension. If R≥11 and R>r or r≥13, K<2R. For R=r=11, X must be high in 5 if B is binary, but to prove that binary restriction one can reason first that 5 cannot be jointly high with R since 5R>K. Thus X must be high in 5 or a larger axis: otherwise the four-high requirement fails (there are only two primes below 5). Hence L(X)≥5 and K−5<2R. The same argument applies to R=r=7, since 5R>K and K−5<2R. Joint high in B along any other axis would cost ≥2R by the [atom bound](https://github.com/eliottcassidy2000/math/blob/9589bda3043ffd8e71d0659b2ca391b277ccd4c0/research/mixed_prime_first_fraction_all_banks_atom_bound_20261214.md), so B is R times the binary checkerboard, oriented positively.

We have L(X)≤K−R. If R=r, the other axes are just 2,3,5. If R>r≥11, then K−R≤79/8<r, so again only those three axes can be high. If r=7 and R≥13, K−R≤47/8<7. The sole exceptional possibility is r=7 and R=11, when X has raw budget 63/8. If X is high in 7, its high 7-slice is 7 times a binary cube by the atom bound (<14). Any further high axis s in X would have a high s-slice in its first 7-slice with mass at least s/2 in the normalized X units, after including its forced opposite in the middle 7-slice. More explicitly: off the support of that binary 7-slice the other two 7-slices are opposites. On a fixed high s level, one of them is a zero-line array of dimension two less than X with an atom ≥s. The two opposite copies give absolute mass at least s/2, disjoint from the ≥7 already contributed on the support of the binary high 7-slice and its cancelling fibers. Thus L(X)≥7+s/2≥8>63/8. This excludes all companions high in 7 that could have three high axes.

## Exact bounded replay

Once all optional binary factors are stripped, X has three axes (2,3,5) with L(X)≤95/8. An entry is therefore at most 11 in absolute value, giving a 5×4×3 box. Enumerate its rectangular prefixes, including endpoints, by the product-valuation divisibility. A prefix ending at e has magnitude ≤95/8 by the eight complementary boxes, and is divisible by ∏p_i^e_i because replacing each prefix by its complement changes only the sign, and entries in the complementary box have that divisor. A prefix with any last coordinate vanishes. Applying one difference in each coordinate reconstructs the full array: a single weighted prefix coefficient produces eight signed entries on a unit cube. These bounds justify the finite independent coefficient ranges below, and the exact norm on four axes supplies the final test.

For R≥13, every absolute-prefix comparison stabilizes: on the middle slice at a binary-cube site, precisely one old-axis prefix contains a term ±R. The perturbation has absolute value ≤95/8<R, by the same complementary-box bound for a partial sum with fixed other coordinates. Thus each candidate is R plus a constant; outside that cube no candidate contains R. The last slice also contributes exactly eight times R, and the net cost is R plus a constant in normalized units. It suffices to replay R=7,11,13 separately. The following is the bounded replay; the terms with high mask 7 select all three high axes in X.

~~~js
const P=[2,3,5], sz=[5,4,3], str=[1,5,20], N=60, cap=95;
const coord=Array.from({length:N},(_,i)=>str.map((u,j)=>Math.floor(i/u)%sz[j]));
const terms=[];
for(let i=0;i<N;i++){
  const e=coord[i], w=e.reduce((m,v,j)=>m*P[j]**v,1);
  if(e.some((v,j)=>v===sz[j]-1)||8*w>cap)continue;
  const sites=[];
  for(let mask=0;mask<8;mask++){
    let k=i,s=w;
    for(let j=0;j<3;j++)if(mask>>j&1){k+=str[j];s=-s;}
    sites.push([k,s]);
  }
  terms.push({w,sites});
}
terms.sort((a,b)=>b.w-a.w);
const X=new Int32Array(N), Rs=[7,11,13], hist=Rs.map(()=>({}));
const B=Rs.map(r=>coord.map(c=>c.every(v=>v<2)?r*(-1)**(c[0]+c[1]+c[2]):0));
let boxes=0, high=0;
function norm(j){
  const Y=B[j], r=Rs[j], A=[X,Y.map((y,i)=>-X[i]-y),Y];
  let s=0;
  for(let i=0;i<N;i++)for(let l=0;l<3;l++){
    const v=A[l][i]; let a=0;
    for(let k=0;k<l;k++)a+=A[k][i];
    let m=Math.abs(a)+Math.abs(a+v);
    for(let k=0;k<3;k++){
      let b=0;
      for(let h=1;h<=coord[i][k];h++)b+=A[l][i-h*str[k]];
      m=Math.max(m,Math.abs(b)+Math.abs(b+v));
    }
    s+=m;
    if(s>16*r+190)return;
  }
  const offset=s-16*r;
  if(offset%4===2)hist[j][offset]=(hist[j][offset]||0)+1;
}
function dfs(i){
  if(i===terms.length){
    boxes++; let l=0,mask=0;
    for(let k=0;k<N;k++)if(X[k]){
      l+=Math.abs(X[k]); if(l>cap)return;
      for(let j=0;j<3;j++)if(coord[k][j]>=2)mask|=1<<j;
    }
    if(mask!==7)return;
    high++; Rs.forEach((_,j)=>norm(j));return;
  }
  const {w,sites}=terms[i], lim=Math.floor(cap/(8*w));
  for(const [j,v] of sites)X[j]-=lim*v;
  for(let c=-lim;c<=lim;c++){
    dfs(i+1);
    for(const [j,v] of sites)X[j]+=v;
  }
  for(const [j,v] of sites)X[j]-=(lim+1)*v;
}
dfs(0);
const ans='{"154":1,"166":4,"174":4,"178":1,"186":4,"190":2}';
if(boxes!==3586275||high!==1488||hist.some(h=>JSON.stringify(h)!==ans))
  throw [boxes,high,hist];
~~~

A chart at a larger R has the same relative census. Its first eighth is R+77/8, so the only possible later prime under K is R=r+2, and only its first level fits. The bank then adds one new trade at r+93/8. Compare the archival [unequal-depth Hensel action](https://github.com/eliottcassidy2000/math/blob/76905bc87fe2f589f7c1748a8d88873b34c99b00/01-canon/theorems/THM-3446-weighted-depth-commuting-hensel-lattice-action.md): removing a visible deep contribution is useful only when the remaining cost comparison is stable, here proved under a strict prefix bound rather than assumed.
