# Thickening marked Roth cosets restores rank, but the first repair lives on the form divisor

[The character-block calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f90ed2860f4e42164b0bd5e93189f0425f00253e/notes/first-roth-carry-restricted-coset-ranks.md) determines the first binomial carry rank on retained powered-head addresses. [The near-full unthickened result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0eb94e5c66afae53bb1da2974e8f8f466b827604/notes/first-roth-carry-coset-unions-near-full-rank-bound.md) gives a complementary bound. Here we thicken the *same* marked cosets and identify exactly where the first restored read lives. This is a finite graph calculation, not a released terminal witness.

## Multiplicity replaces the number of cosets

Over F_p, put L(t)=Σ_{r=1}^{p−1}t^r/r. Absorb the nonzero scalar α into the row addresses and divide the carry by its invertible column factor v, including in each local jet algebra. The kernel is then L(u/v). Let H have order h and index g=(p−1)/h. At retained row coset aH take multiplicative jets u=aξ(1+s) through order m_a−1, and at retained column coset bH take v=bη(1+t) through order n_b−1. All multiplicities are positive integers. The same character decomposition gives a block for i=1,…,h; its entry at (a,j),(b,k) is
```
Σ_{r=i mod h, 1≤r<p} (a/b)^r binom(r,j) binom(−r,k)/r.
```
The block is a product of a row evaluation matrix, an invertible diagonal matrix with entries 1/r, and the transpose of a column evaluation matrix. The row matrix has rank min(g,Σm_a). Indeed a lane polynomial has shape u^i P(u^h) with deg P<g. Each u^i is a unit on the marked cosets; u↦u^h is an invertible change of local jet parameter at a unit. Thus its row kernel consists of P divisible by Π_a(T−a^h)^m_a. The column matrix has rank min(g,Σn_b) by taking v^−1 in the same argument. This works also with unequal multiplicities, and does not require choosing a single jet index across distinct cosets.

In particular, put A=min(g,Σm_a) and B=min(g,Σn_b). Each lane has rank between max(0,A+B−g) and min(A,B), with equality to min(A,B) if either side saturates g. Thus if both multiplicity sums reach g, the exact total rank is p−1; if just one does, the other side has full rank up to g in every lane. For opposite retained single cosets at index two, first jets on both sides give p−1; first jets on just one side give h, including the case that originally lost one character. Adding jets past saturation cannot add further rank.

## Exact first-jet repair, sector by sector

With only the row side thickened from value to first jet, the new j=1 row in lane i is
```
Σ_{l=0}^{g−1}(a/b)^(i+lh) = g(a/b)^i · 1_{aH=bH}.
```
It therefore gives a separate, named pivot for each coset marked on both sides, and nothing else. With uniform first jets on the row, if I and J denote the two coset sets, exact lane rank is
```
|I∩J| + rank M_i(I, J \ I).
```
Here M_i is the original value matrix; remove pivot columns and retain all original value rows. If just some rows are thickened, replace I∩J by the subset of those marked on both sides. A column-only first jet is the transpose statement up to sign.

More pointedly, at the *individual* powered-head pair, the normalized read is (u∂_u)L(u/v)=Σ_{r=1}^{p−1}(u/v)^r. It is zero unless u=v, where it equals −1. In the original units this is αu=v, exactly the binomial divisor F=0. If one discards the root coordinates from the measurement grid, neither the row-only nor the column-only first jet adds any read at all; taking both separately (but not their mixed derivative) does not repair the loss. This pinpoints why the [fixed-output normalized slope tangent](https://github.com/eliottcassidy2000/absolute-shtuka/blob/740d41afdc92146c33d0179236e8bd2d21c63e6d/notes/roth-fixed-output-tangent-exact-form-divisor-pole.md), which is available only off F and whose slope speed is t, cannot use the first-jet repair: up to the nonzero d factor in the powered slope its derivative is zero at every regular address. This is for the normalized *mixed carry*; differentiating its removed column scaling can add a multiple of a value read, not a new normalized direction.

Contrast value-to-first-jet comparison with differentiating on *both* axes: at a nonroot ratio q=u/v, the mixed logarithmic derivative is −Σ r q^r=q/(q−1), a nonzero read. This follows by differentiating the geometric sum before evaluating q^(p−1)=1 in F_p, and is not a promise that the fixed-output tangent or the source admits that two-variable mixed operation.

## A weighted Smith comparison that keeps the named jet

Put a formal parameter π on the precision of an added jet: the jth row jet costs π^j, and the kth column jet π^k. This is a formal price model, **not** the axis parameter in the original Roth graph. For one coset on each side and index two, take both value and first jet. Each lane has a constant invertible 2×2 matrix by the saturation theorem. After inserting the prices the determinant has valuation 2. If the original value entry is nonzero, the Smith exponents are (0,2). If it vanishes, both off-diagonal entries are units before pricing (they must be so since the unpriced determinant is a unit), so the prices are (1,1). Thus the missing half-coset character is exactly the lane with the equal split of the same total cost. For general index g, with one coset per side and jet orders 0 through g−1, the rank is g and the determinant price is always g(g−1); it does not determine the intervening Smith exponents. Compare the [actual vertical Euclidean Smith board](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e940640c4de4a31d592719cdb4628d26594ce132/notes/roth-binomial-vertical-smith-euclidean-spectrum.md): it prices the original axis, not this inserted jet parameter.

## What is still not transferred

Thickening a coset is a local algebra operation. A rank count does not pay for the corresponding marked rows; see the [discounted CRT remainder test](https://github.com/eliottcassidy2000/math/blob/528619084008c822f3c49ca50a37e175c7883da3/research/roth_fixed_axis_discounted_slope_jet_interpolation_20261215.md), [weighted marked staircase](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/weighted-elimination-marked-staircase.md), and [released two margins](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M10391.lean#L35-L68). In particular the one-sided first repair of a lost half-coset character lives precisely on addresses where the regular fixed-output read is unavailable. A source check needs a different derivative or a polynomial lift that pays for the pole at that named address.

Replay: 10,422 block checks including 9,391 saturated-rank cases and 2,394 singleton index-two cases.
```js
console.log((()=>{
const pow=(a,e,p)=>{let r=1;for(e=(e%(p-1)+p-1)%(p-1);e;e>>=1,a=a*a%p)if(e&1)r=r*a%p;return r};
const rk=(A,p)=>{A=A.map(a=>a.map(v=>(v%p+p)%p));let r=0;if(!A.length)return r;for(let j=0;j<A[0].length;j++){const k=A.findIndex((a,i)=>i>=r&&a[j]);if(k<0)continue;[A[r],A[k]]=[A[k],A[r]];const B=A[r].map(v=>v*pow(A[r][j],-1,p)%p);for(let i=r+1;i<A.length;i++){const c=A[i][j];if(c)A[i]=A[i].map((v,k)=>(v-c*B[k]+p*p)%p)}r++;}return r};
const choose=(r,j,p)=>{let a=1;for(let k=0;k<j;k++)a=((a*(r-k)%p)*pow(k+1,-1,p))%p;return a};
let n=0, half=0, exact=0, sc=0;
for(const p of [3,5,7,11,13,17,19,23,29,31,37,41,43])for(let g=1;g<p;g++)if((p-1)%g===0){
const h=(p-1)/g, reps=[...new Map(Array.from({length:p-1},(_,i)=>[pow(i+1,h,p),i+1])).values()];
const coeff=(i,a,b,j,k)=>Array.from({length:g},(_,l)=>i+l*h).reduce((s,r)=>(s+pow(a*pow(b,-1,p)%p,r,p)*choose(r,j,p)*choose(-r,k,p)*pow(r,-1,p))%p,0);
for(let z=0;z<18;z++){
let I=reps.filter((_,i)=>((z*3+i*7+(i*z)%5)%11)<5),J=reps.filter((_,i)=>((z*7+i*3+(i*z)%7)%13)<6);
if(!I.length)I=[reps[z%g]];if(!J.length)J=[reps[(2*z+1)%g]];
let m=1+z%Math.min(g,4),q=1+(z>>1)%Math.min(g,4);
for(let i=1;i<=h;i++){
const rank=(I,J,m,q)=>rk(I.flatMap(a=>Array.from({length:m},(_,j)=>J.flatMap(b=>Array.from({length:q},(_,k)=>coeff(i,a,b,j,k))))),p);
const R=rank(I,J,m,q), A=Math.min(g,I.length*m),B=Math.min(g,J.length*q);
if(R<Math.max(0,A+B-g)||R>Math.min(A,B))throw Error("bounds");
if(A===g||B===g){if(R!==Math.min(A,B))throw Error("exact");exact++}
const K=I.filter(a=>J.includes(a)), C=J.filter(b=>!K.includes(b));
if(rank(I,J,2,1)!==K.length+rank(I,C,1,1))throw Error("overlap");sc++;
if(g===2){
const a=I[0],b=J[0];
if(rank([a],[b],2,2)!==2||rank([a],[b],2,1)!==1||rank([a],[b],1,2)!==1)throw Error("index two");half++;
}
n++;
}
}
}return {n,exact,sc,half};
})());
```
