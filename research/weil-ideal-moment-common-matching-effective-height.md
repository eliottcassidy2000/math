# Common-matching loss bounds primitive height

For disjoint equal-size integer lists, take a labeled bijection (a_i,b_i), define d_i=|a_i−b_i|, and form both row and column LCMs of the cross-distance matrix. Write the row loss as the product of row LCMs divided by Πd_i, and the column loss analogously. The loss framework comes from the [split-frontier atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/3926be886a30ae1792bfda1a23f5bc727d70c895/abstract-concepts/gilbreath-ideal-moment-split-frontier-matching-loss.md); see also [Cauchy's local splitting tree](https://github.com/eliottcassidy2000/math/blob/a9c6db1deb4e98d714469692ebf4f2fd17dff840/research/gilbreath-ideal-moment-alias-prime-power-splitting-tree.md).

**Theorem.** Suppose the two lists have equal first and second moments and both losses for some bijection are at most the integer K. Up to common translation and scaling, there are only finitely many such integer pairs, and their primitive span is at most
```
240 n^3 K^4 (2 K^2)^(2n−4).
```
For ideal integer moment aliases with n≥3, the two losses are equal: at every prime, the row and column maxima sum to the same frontier mass times depth. In particular there is no family of primitive ideal pairs of bounded loss and unbounded span. This puts the nonsymmetric quartic minimum in principle within finite search; it does not yet provide its value. The symmetric sharp answer is [Hardy's 2500](https://github.com/eliottcassidy2000/math/blob/0fb5b5e15f77344300393ab944f5be6033429022/research/hardy-gilbreath-symmetric-quartic-sharp-common-matching-loss.md).

## Proof: reconstruct the two displacement directions, then glue by the second moment

Let δ_i=a_i−b_i. All δ_i are nonzero, and their sum is zero. Separate the positive and negative indices and choose an anchor i in each group. If j is in i's group, then
```
(a_i−b_j)+(a_j−b_i) = δ_i+δ_j.
```
One of these cross-distances e has magnitude at least (d_i+d_j)/2. Both the LCM at its anchor endpoint (a row or a column), and the LCM at its other endpoint, are multiples of e. Each respective quotient relative to that endpoint's matching distance is an integer at most K: the individual quotients multiply to the corresponding total loss. Consequently, for suitable positive integers α,β≤K, q≤2α, r≤2β,
```
e = α d_i/q = β d_j/r.
```
Here e denotes the absolute distance and its sign is retained separately. Thus d_j/d_i=αr/(qβ), and the signed cross-distance determines both a_j and b_j relative to a_i once the group's sign is known. In particular d_j≤2K d_i, since e≤K d_i. On setting d_i to D_g, the product of the chosen qβ over the m_g−1 nonanchor indices, every relative coordinate in that group is integral and has absolute value at most 5K D_g. Also D_g≤(2K²)^(m_g−1). For a singleton group use D_g=1.

Write H_g for the sum of the d_j in that normalized group, so H_g≤2nK D_g. The first moment says the two original signed displacement masses have equal magnitude. Therefore the groups may be rescaled by H_other and glued with a common displacement mass H=H_+H_−; this is equivalent to the original pair up to a single overall scale, before choosing the relative group translation. Every resulting integral coordinate has absolute value at most R=10nK² D_+D_−. If D_2 is the signed difference of the two square sums with both anchors at zero, then
```
|D_2| = |Σ δ_j(a_j+b_j)| ≤ 4RH.
```
Translating one group changes D_2 at slope ±2H, so the second moment gives its unique translation, of magnitude at most 2R. Moreover D_2 is even, since squares are congruent to their arguments mod 2 and Σ δ_j=0. Multiplying by H now clears all denominators and gives span at most 6RH. Substitute H≤4n²K²D_+D_− and D_+D_−≤(2K²)^(n−2). Common translation and division by the total gcd only reduce span.

The argument is also a finite algorithm without looping over all heights: specify the directions, anchor links, bounded quadruples and signs, recover the normalized coordinates, and check all actual distances, moments and losses. The [cubic factorial proof](https://github.com/eliottcassidy2000/math/blob/3bb5dcf9951299016681a7e88a82cedf2ccd5f1c/research/ramanujan-gilbreath-ideal-moment-common-matching-factorial-loss-sharp-cubic-eight.md) instead gives a lower bound from the ordered line. [The CRT wheel alignment of the span-150 pair](https://github.com/eliottcassidy2000/math/blob/8593dbc7bf4abbc1d96d219020652bdb835e6256/research/weil-gilbreath-span-150-joint-prime-wheel-and-density.md) distinguishes individual from joint observations; here the second moment resolves the last relative translation left by the two-sided distance data.

## Finite nonsymmetric quartic benchmark

Among quartets with combined span at most 180, the least nonsymmetric loss is 1,568,000. One normalized pair is (0,9,18,31) and (3,4,21,30); the best matching in one-based column indices is (3,4,1,2), with edge product 21·21·15·27 and row LCMs (420,420,420,3780). The ten normalized attainers in this cap are the primitive pair and its reflected image, with scales 1 through 5 (order of the two lists ignored). This is a cap result and an explicit global upper bound, not a proof that 2500 excludes every nonsymmetric pair. The scan uses the same translation-invariant grouping by centered second and third moments as the [width-seven tetrahedral census](https://github.com/eliottcassidy2000/math/blob/c7118e8c263bdbc4f2529b433fe2e1cd8f7d6767/research/gilbreath-width-seven-strict-span-113.md), but does not filter for full sign equality or prime windows.

```js
function next(H){
const M=new Map,U=[];
const tape=(a)=>{let y=a.slice(1).map((v,i)=>v-a[i]),s=0;while(y.length>1){y=y.slice(1).map((v,i)=>{let d=v-y[i];s=3*s+1+Math.sign(d);return Math.abs(d);});}return [s,y[0]];};
for(let a=1;a<H-1;a++)for(let b=a+1;b<H;b++)for(let c=b+1;c<=H;c++){
const s=a+b+c,q=4*(a*a+b*b+c*c)-s*s,t=8*(a**3+b**3+c**3)-6*s*(a*a+b*b+c*c)+s**3;
const k=[s%4,q,t].join(); if(!M.has(k))M.set(k,[]);M.get(k).push([s,a,b,c]);}
for(const g of M.values())for(let i=0;i<g.length;i++)for(let j=i+1;j<g.length;j++){
let [u,v]=[g[i],g[j]].sort((x,y)=>y[0]-x[0]);const shift=(u[0]-v[0])/4; const a=[0,...u.slice(1)],b=[shift,...v.slice(1).map(t=>t+shift)];U.push([a,b]);}
return U.sort((x,y)=>Math.max(x[0][3],x[1][3])-Math.max(y[0][3],y[1][3]));}
const gcd=(a,b)=>b?gcd(b,a%b):a;const lcm=(a,b)=>a/gcd(a,b)*b;
const pm=[];for(let a=0;a<4;a++)for(let b=0;b<4;b++)if(a!==b)for(let c=0;c<4;c++)if(c!==a&&c!==b)pm.push([a,b,c,6-a-b-c]);
function loss(A,B){const D=A.map(a=>B.map(b=>Math.abs(a-b)));const row=D.map(x=>x.reduce(lcm,1));let max=0,P=[];for(const p of pm){let z=p.reduce((s,j,i)=>s*D[i][j],1);if(z>max){max=z;P=p;}}return {V:row.reduce((z,u)=>z*BigInt(u),1n)/BigInt(max),P,row,D};}
const H=180,U=next(H);let best=null,B=[];
for(const [x,y] of U){if(Math.max(x[3],y[3])>H)continue;
 if(x[0]+x[3]===x[1]+x[2]&&y[0]+y[3]===y[1]+y[2])continue;
 const D=loss(x,y);if(best===null||D.V<best){B=[];best=D.V;}if(D.V===best)B.push([x,y,D.P,D.row,D.D]);}
if(best!==1568000n||B.length!==10)throw Error('census');
console.log({H,groups:U.length,best:String(best),B});

```
