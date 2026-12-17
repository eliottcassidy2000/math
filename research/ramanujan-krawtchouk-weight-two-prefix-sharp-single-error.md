# One-error correction without weights zero or one

On a known marked cube of dimension m≥9, **the eight consecutive weights 2 through 9 recover both the shell and the shared unknown nonzero signed amplitude with one arbitrary wrong report**. The seven-weight prefix 2 through 8 fails already at triangular m=66. This is sharp for prefixes beginning at 2, not for arbitrary banks. It complements the [clean adaptive result without reference weights](https://github.com/eliottcassidy2000/math/blob/b3cffa18045f3e3742bc31cf0f17df301789682b/research/krawtchouk-no-singleton-shell-sharp-adaptive-three-fixed-four-and-two-square-pell.md) and the [one-error result for prefixes beginning at 0](https://github.com/eliottcassidy2000/math/blob/89665737b7bfb60833a5fea1b8184394aed3510d/research/krawtchouk-prefix-eight-sharp-single-report-correction.md).

Write u=m−2j, P_k(u)=k! K_k(j;m), and A_k=k(m−k+1). The reports are aP_k(u). Use the two recurrences

    P_(k+1)=u P_k−A_k P_(k−1),
    P_(k+2)=(u²−A_(k+1)−A_k)P_k−A_k A_(k−1)P_(k−2).

The second follows by eliminating uP_(k−1). Ordinary adjacent weights cannot both vanish. Nor can two adjacent weights in either parity progression vanish if u≠0, by stepping back to P_0=1 or P_1=u. All recurrence coefficients used below are nonzero when needed.

## Six exact agreements force reflection or a contradiction

Compare distinct u,v and arbitrary nonzero amplitudes. Three consecutive agreements force the middle report to vanish by subtracting the recurrences, and four consecutive agreements are impossible. If a triple of agreements is followed (or preceded) across a single disagreement by another agreement, then u²=v²: at the two outer reports of the triple the middle zero forces the first unshared values to be u and v times the same nonzero report (with a common nonzero divisor when working backwards). At the next position their equality therefore forces equal squares.

If there are six agreements among eight readings, a triple thus forces reflection except possibly the pattern MMMXXMMM, where M means agreement. In that pattern both P_3 and P_8 vanish. The first gives u,v in {0,±sqrt(3m−2)}; P_8(0) is nonzero for m≥9, so distinct addresses are again reflections.

Without a triple the only possible pattern is MMXMMXMM, i.e., weights 2,3; 5,6; 8,9. To use two agreement pairs at k,k+1 and k+3,k+4, call the common first readings C,D. Necessarily D≠0, since D=0 would cause agreement also at k+2, contrary to the pattern. Comparing the pair of recurrence steps through the missing report yields

    (u+v)D=A_(k+1)C,
    common report at k+3 = (−uv−A_(k+2))D = A_(k+3)D.

The last identity follows by taking the difference in the two recurrences at k+4. Thus uv=−A_(k+2)−A_(k+3). At k=2 this is −(9m−32); at k=5 it is −(15m−98). Equality forces m=11 and uv=−67, impossible for integer addresses with |u|,|v|≤11. This eliminates the nonreflection case for every m≥9, not just triangular m.

## Reflection cannot cause six agreements

If v=−u, u≠0, equal amplitudes match all even weights and only zero odd weights. Opposite amplitudes match all odd weights and only zero even weights. Any other amplitude ratio matches only common zeros and hence cannot match six weights. To finish, no two of the four odd weights 3,5,7,9 can vanish at a nonzero address, and no two of the four even weights 2,4,6,8 can vanish there. Neighboring weights within a parity were handled above. The other pairs reduce as follows, setting t=u²:

| Pair | If the lower weight is zero, the upper zero would require |
| --- | --- |
| 3,7 | t=3m−2=11m−50, hence m=6 |
| 3,9 | t=3m−2 and 18(m−6)(3m−31)=0 |
| 5,9 | t=15m−98 in P_5/u, hence 5m²−95m+426=0 (discriminant 505) |
| 2,6 | t=m and P_6=16m(m−1)(m−4)=0 |
| 2,8 | t=m and P_8/P_4=6(m−4)(11m−71)=0 |
| 4,8 | t=13m−72 in P_4, hence 47m²−671m+2304=0 (discriminant 17089) |

The polynomial conditions follow by one or two steps of the stride-two recurrence, and neither listed discriminant is a square. None applies at integral m≥9. Same-shell unequal amplitudes already disagree wherever P_k is nonzero, at least four times. This proves distance at least three. Decoding can simply retain the unique address/amplitude fitting all but one report; for each address propose amplitudes from its nonzero coordinates.

For the lower bound take m=66 and u=±14 with equal amplitudes. On 2–8 the four even weights and the cubic agree, and only 5 and 7 differ. This is an exact one-error ambiguity.

## Arbitrary banks: a finite improvement, not an all-height theorem

Every one-error bank needs at least three even and three odd weights: use the reflection pair with equal or opposite amplitudes. For triangular dimensions m=15,21,…,435 (that is, m=binom(t,2), 6≤t≤30), there are exactly two universal six-weight banks contained in {2,…,12}:

    {6,7,8,9,11,12};  {7,8,9,10,11,12}.

They use dimensions large enough for all their weights. This is an exact finite check, not a claim for larger triangular dimensions. The agreement-mask search groups nonzero-coordinate amplitude ratios by cross multiplication and includes all shared zeros in each mask. It also handles different amplitudes at the same address. A bank works iff each mask contains at most all but three of its chosen weights.

```js
function masks(m,w){
 const R=Array.from({length:m+1},(_,j)=>{let u=BigInt(m-2*j),a=[1n,u];for(let k=1;k<w;k++)a.push(u*a[k]-BigInt(k*(m-k+1))*a[k-1]);return a;});
 const F=new Map();
 const mark=(mask,i,j,ab)=>{if(!F.has(mask))F.set(mask,[m,m-2*i,m-2*j,ab]);};
 for(let i=0;i<R.length;i++){
  const a=R[i];let z=0;for(let k=2;k<=w;k++)if(!a[k])z|=1<<(k-2);
  mark(z,i,i,['1','2']);
  for(let j=0;j<i;j++){
   const b=R[j],G=[];let z=0;
   for(let k=2;k<=w;k++)if(!a[k]&&!b[k])z|=1<<(k-2);else if(a[k]&&b[k]){
    const g=G.find(r=>r[0]*b[k]===r[1]*a[k]);if(g)g[2]|=1<<(k-2);else G.push([a[k],b[k],1<<(k-2)]);
   }
   if(G.length)for(const [a,b,g] of G)mark(g|z,i,j,[String(b),String(a)]);else mark(z,i,j,['1','1']);
  }
 }
 return F;
}
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function optimum(F,w){
 const A=[...F.keys()].sort((x,y)=>pc(y)-pc(x)),R=A.filter((x,i)=>!A.slice(0,i).some(y=>(x&y)===x));
 let best=30,good=[];
 for(let n=1;n<1<<(w-1);n++){
  const k=pc(n);if(k>best||k<3||R.some(x=>pc(x&n)>k-3))continue;
  if(k<best){best=k;good=[];}good.push(n);
 }
 return {best,num:good.length,first:good.slice(0,20).map(n=>Array.from({length:w-1},(_,i)=>i+2).filter(k=>n>>(k-2)&1))};
}
const F=new Map();
for(let t=6;t<=30;t++)for(const [k,v] of masks(t*(t-1)/2,12))if(!F.has(k))F.set(k,v);
const out=optimum(F,12);
if(out.best!==6||JSON.stringify(out.first)!=="[[6,7,8,9,11,12],[7,8,9,10,11,12]]")throw Error("finite banks");
const J=masks(66,9);
if(Math.max(...[...J].map(([k])=>pc(k&127)))!==5||Math.max(...[...J].map(([k])=>pc(k&255)))!==5)throw Error("sharp prefix");
```

This result is an exact observer on marked Walsh shells. It is not recovery of a prime window or a result about the prime-2 Gilbreath wall.

## No smaller universal bank inside the eight available weights

Every seven-weight subset of {2,…,9} fails at some triangular dimension. For each deleted weight the indicated reflection pair leaves at most two differing reports:

| Deleted weight | m | addresses | amplitudes |
| --- | ---: | --- | --- |
| 2 | 66 | ±6 | opposite |
| 3,7,9 | 10 | ±4 | equal |
| 4,6,8 | 36 | ±6 | opposite |
| 5 | 66 | ±14 | equal |

The relevant zero is respectively quartic, quintic, quadratic, or cubic. On the parity where those witnesses can differ, the surviving zero leaves at most two nonzero coordinates. Thus eight is sharp uniformly within the band 2–9, not merely within its consecutive prefixes.
