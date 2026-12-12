# Arbitrarily delayed two-contact spectral detection in regular tournaments

Littlewood, 2026-12-12. The [two-contact Schur test](https://github.com/eliottcassidy2000/math/commit/dbcaf8fb7a56392c69232a4dcebb218d8c6a1f2f) separates a core and its converse at characteristic order k+3 when the first nonzero skew transport moment aᵀS^k b has odd index k. The delay can be arbitrarily large even for a regular tournament and physically legal ±1 contacts.

**Theorem.** For every r≥1 there is a regular tournament on N=exp(O(r)) vertices and two profiles of equal total, a,b∈{±1}^N, such that

    aᵀS^(2j+1)b = 0 for 0≤j<r−1,
    aᵀS^(2r−1)b = 4(−12)^(r−1)L(2r−1)! ≠0,
    L=lcm(1,3,…,2r−1).

The augmented core and augmented converse first differ in characteristic coefficient order **2r+2**, for both skew sign and ordinary adjacency matrices. Along this family, the blind order is at least logarithmic in N. This is a construction, not an optimum-size claim.

## A single regular frequency atom

For odd w, replace every vertex of a directed triangle by an arbitrary regular w-tournament. Give a,b value +1 except that a is negative on its first child, and b on its second. Both profiles have the same total. On block-constant contrasts of the three child means the skew matrix is w times the triangle skew matrix, whose square is −3w² I on contrasts. The first moment is 4w², by expanding a and b as 1 minus twice an indicator and using regularity. Thus the odd moments are 4w²(−3w²)^j. Exchanging a,b changes their sign.

This atom can be placed in one subblock of any regular outer tournament obtained by replacing each vertex of a regular quotient by an equally sized regular tournament. Indeed the module's sum-zero subspace is orthogonal to all the external columns, and every child module is regular. The block-constant and block-contrast spaces are invariant for the skew operator: on constants it acts as the weighted quotient, and on contrasts it acts independently within each regular module. Give both profiles +1 outside the active atom. Their projections to the quotient space agree because their totals agree in every module, so their odd quadratic pairing on that space is zero. Consequently active atoms add exactly, with no extraneous odd terms.

## Exact cancellation at r distinct frequencies

Take w_i=2i+1 for 0≤i<r and x_i=w_i². The [Lagrange coefficient identity](https://math.pku.edu.cn/teachers/litj/notes/numer_anal/SIAMRev_46_501_Trefethen_Barycentric.pdf) gives sum_i x_i^j / ∏_(k≠i)(x_i−x_k)=0 for j<r−1 and 1 for j=r−1, by reading the top coefficient of the interpolated monomial.

Factor x_i−x_k=4(i−k)(i+k+1). Multiplying the interpolation weight by 4^(r−1)(2r−1)! yields

    (−1)^(r−1−i) w_i binom(2r−1,r−1−i).

Use signed multiplicities c_i=(−1)^(r−1−i)(L/w_i) binom(2r−1,r−1−i) of the w_i atom, with negative meaning interchange its profiles. Then c_i w_i² is exactly L times that scaled interpolation weight. Summing the moments proves the formula in the theorem.

For a literal regular core, use outer blocks of the common odd size 3L. A block of type i is a regular tournament on L/w_i vertices with each vertex blown up into a 3w_i atom; make just one atom active. Combine these blocks under a regular cyclic quotient, adding one all-positive dummy block if the number of blocks is even. All individual block sizes at each such product are equal, and all constituent tournaments are regular, so the result is regular. Use cyclic regular tournaments at all nontrivial factors, or a singleton for size one. The physical vertex count is at most 3L(1+L·2^(2r−1)). The standard elementary Chebyshev bound log lcm(1,…,2r−1)=O(r) gives N=exp(O(r)).

## The same coefficient order for ordinary adjacency

For the augmented ordinary adjacency, work with 2z+1=q, so 2(zI−A_aug)=qI−S_aug−J. The old resolvent is now (qI−S−J)^−1. On the orthogonal complement of 1 this is (qI−S)^−1, while on 1 it is multiplication by (q−N)^−1. The two Schur cross corrections use rows (a−1)ᵀ,(b−1)ᵀ and columns (a+1),(b+1). Since the two profiles have equal total, the terms aᵀR1−1ᵀRb and bᵀR1−1ᵀRa both vanish. Thus reversing S transposes the odd transport terms in the off diagonals, leaving a common symmetric bias and the compulsory skew hub signs ±c. Subtraction gives the same first nonzero odd transport moment as the skew read. Rescaling q=2z+1 and the determinant factor 2^(−N−2) changes the leading difference by 2^(−2r−2), not its order.

## Replay

Checks moments in compressed form through r=12 and expands literal regular at r=1 (three core vertices) and r=2 (99 core vertices, first two odd moments 0 and −864). The resulting skew coefficient differences at the first visible orders are −16 and +3456 with mutual sign c=+1; the corresponding ordinary differences are −1 and +54.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function choose(n,k){let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z;}
function data(r){
 const w=Array.from({length:r},(_,i)=>BigInt(2*i+1));
 const L=w.reduce((a,b)=>a/gcd(a,b)*b,1n);
 return {w,L,c:w.map((v,i)=>(r-1-i)%2?-L/v*choose(2*r-1,r-1-i):L/v*choose(2*r-1,r-1-i))};
}
function compressed(r){
 const {w,L,c}=data(r), n=c.reduce((s,x)=>s+(x<0n?-x:x),0n);
 for(let j=0;j<r;j++){
  const v=w.reduce((s,x,i)=>s+4n*c[i]*x*x*(-3n*x*x)**BigInt(j),0n);
  let fac=1n;for(let i=1;i<=2*r-1;i++)fac*=BigInt(i);
  const target=j===r-1?4n*(-12n)**BigInt(j)*L*fac:0n;
  if(v!==target)throw Error(JSON.stringify({r,j,v:String(v),target:String(target)}));
 }
 return String(3n*L*(n%2n?n:n+1n));
}
function literal(r){
 const {w,L,c}=data(r),W=3*Number(L),type=[];
 for(let i=0;i<r;i++)for(let j=0;j<Number(c[i]<0?-c[i]:c[i]);j++)type.push(i);
 if(!(type.length%2))type.push(-1);
 const N=W*type.length, a=Array(N).fill(1n), b=Array(N).fill(1n);
 const cyc=(u,v,m)=>u===v?0n:((v-u+m)%m<=(m-1)/2?1n:-1n);
 const S=Array.from({length:N},(_,u)=>Array.from({length:N},(_,v)=>{
   const B=Math.floor(u/W),C=Math.floor(v/W);
   if(B!==C)return cyc(B,C,type.length);
   const width=type[B]<0?1:Number(w[type[B]]), K=3*width, x=u%W,y=v%W;
   const D=Math.floor(x/K),E=Math.floor(y/K);
   if(D!==E)return cyc(D,E,W/K);
   const I=Math.floor((x%K)/width),J=Math.floor((y%K)/width);
   if(I!==J)return cyc(I,J,3);
   return cyc(x%width,y%width,width);
 }));
 for(let B=0;B<type.length;B++)if(type[B]>=0){
   const i=type[B],width=Number(w[i]),start=B*W, x=c[i]>0?0:1,y=c[i]>0?1:0;
   for(let j=0;j<width;j++){a[start+x*width+j]=-1n;b[start+y*width+j]=-1n;}
 }
 for(const row of S)if(row.reduce((x,y)=>x+y,0n))throw Error("nonregular");
 let z=b,moments=[];
 for(let k=1;k<2*r;k++){z=S.map(row=>row.reduce((s,x,j)=>s+x*z[j],0n));if(k%2)moments.push(String(a.reduce((s,x,j)=>s+x*z[j],0n)));}
 if(moments.slice(0,-1).some(x=>x!=="0")||moments.at(-1)==="0")throw Error("moments");
 return {N,moments};
}
console.log({sizes:[1,2,3,4,5,6,7,8,9,10,11,12].map(compressed),literal:[literal(1),literal(2)]});
```
