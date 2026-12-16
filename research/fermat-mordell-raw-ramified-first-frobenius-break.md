# The first Frobenius break of the raw ramified Mordell jet

The [ramified calculation below depth p](https://github.com/eliottcassidy2000/math/blob/c85482623da1212af51143242ea85565e0f27479/research/fermat-mordell-prefix-smith-higher-cyclotomic-blocks.md) concentrates the geometric denominator's contribution in the lowest Smith direction. At depth **exactly p**, that rule breaks. The exact split now depends on whether the multiplier has order p or a higher p-power, not just on contact or on the determinant.

Let q≠1 have order p^s. Let L be the spacing of p+1 equal-valued geometric prefixes, so q^L=1. On a p-adic DVR write e=v(p), δ=v(q−1), and α=v(L). Assume the other local coordinate and common numerator factors are integral units. Keep the *actual* denominator q(1+u)−1. The Smith exponents of the p positive Hasse rows are as follows; a range with no terms is omitted.

| Case | Exponents in increasing order |
|---|---|
| odd p, s=1 | α−e, 2α−e, 3α, …, (p−1)α, pα+e−δ |
| odd p, s≥2 | α−e−δ, 2α−(p−2)δ, 3α, …, (p−1)α, pα+e−δ |
| p=2, s=1 | α−e, 2α−e |
| p=2, s≥2 | α−e−δ, 2α+e−δ |

Here δ=e/[p^(s−1)(p−1)]. For example q=ζ₃ and L=3 give **(0,2,7)** in uniformizer precision. The determinant knows their sum, nine, but does not supply the split.

## Reduce the inverse to one corner

Let F=(1+u)^L−1. Apply the unit Pascal column change to write the difference columns as F^j/[q(1+u)−1], j=1,…,p, up to a common integral numerator unit. Put c=binom(L,p); its valuation is α−e. The coefficients of F in degrees below p are divisible by L, so there is an integral coordinate v=u+… in which F=L v+c v^p through degree p. Explicitly take v=Σ_(j=1)^(p−1) binom(L,j)u^j/L through degree p; the p-th power preserves the leading coefficient. In this coordinate the denominator is an integral unit times v−a, with a=v(q⁻¹−1) of valuation δ. The factorization follows by dividing u(v)−u(a) by v−a and observing its constant coefficient is a unit.

Without the denominator, the truncated matrix is diagonal with entries L^j, except for c at row p, column 1. With the denominator, its inverse is the inverse of that matrix multiplied on the right by the lower bidiagonal matrix for multiplication by v−a. Hence the inverse has diagonal −a/L^j, subdiagonal 1/L^j in row j, and the added corner **ca/L^(p+1)** in row p, column 1. Its corner valuation is δ−pα−e. When p=2 this corner coincides with the ordinary subdiagonal. The determinant of the raw matrix has valuation αp(p+1)/2−pδ.

## Compute the minors

For odd p and minor order r≤p−2, take the r largest row indices, use the new corner and use subdiagonals for the other rows. Those columns are distinct. There is only one contributing matching on the chosen rows and columns (the top row of this submatrix is forced to use its subdiagonal, and induction forces the rest). The value attains the sum of the r smallest row minima, so gives the global minimum. This yields the largest raw exponent pα+e−δ and the next exponents down through 3α.

The complementary inverse minors of order p−1 determine the **smallest** raw exponent. If s≥2, any term using the corner in one of these minors must exclude row 1 (which also needs column 1); and on rows 2,…,p it must use diagonals in rows 2 through p−1. Its valuation is −α·Σ_(j=2)^p j+(p−1)δ−e. The ordinary all-subdiagonal term has valuation −α·Σ_(j=2)^p j. The corner term wins strictly since (p−1)δ<e. This proves the smallest exponent α−δ−e. The determinant gives the remaining exponent. For p=2 and s≥2 the smaller corner valuation instead beats the ordinary subdiagonal directly in the 2×2 inverse, giving the stated answer.

If s=1, the competing inverse minor terms can cancel; use the direct entries instead. Factor F=F_p S, with S=Σ_(j=1)^(L/p) binom(L/p,j) F_p^(j−1) and F_p=(1+u)^p−1. The polynomial F_p/[q(1+u)−1] has degree p−1 and reduces modulo the uniformizer to a unit times u^(p−1). Through degree p−1, all coefficients of S have valuation at least α−e: for j≥2 use v(binom(L/p,j))≥α−e−v(j), while the coefficients contributed by F_p^(j−1) to these degrees have valuation at least (j−1)e. (Terms with j>p cannot enter this truncation.) The constant coefficient S(0)=L/p has valuation α−e. Thus the coefficient of u^(p−1) in the first raw column has valuation exactly α−e; no coefficient in any column through degree p has lower valuation. The other columns are multiples by integral powers of F. This proves the minimum, also for p=2. The determinant gives the one remaining direction.

## Direct cyclotomic replay

```js
const bin=function bin(n,k){n=BigInt(n);let b=1n;for(let i=1;i<=k;i++)b=b*(n-BigInt(i-1))/BigInt(i);return b;};
const run=function run(p,d,k,m,bin){
const n=p**(d-1), e=(p-1)*n, L=BigInt(p)**BigInt(k);
const f=Array.from({length:e+1},(_,i)=>Array.from({length:p},(_,j)=>bin(j*n,i)).reduce((a,b)=>a+b,0n));
const zero=()=>Array(e).fill(0n), one=zero();one[0]=1n;
const add=(a,b)=>a.map((x,i)=>x+b[i]), scalar=(a,z)=>a.map(x=>x*z);
function mult(x,y){const a=Array(2*e-1).fill(0n);for(let i=0;i<e;i++)for(let j=0;j<e;j++)a[i+j]+=x[i]*y[j];for(let i=2*e-2;i>=e;i--)if(a[i])for(let j=0;j<e;j++)a[i-e+j]-=a[i]*f[j];return a.slice(0,e);}
const pow=(a,n)=>Array.from({length:n}).reduce(x=>mult(x,a),one);
let pi=zero();if(e===1)pi[0]=-f[0];else pi[1]=1n;
const q=add(one,pi), nk=scalar(q,-1n);
const T=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>{
 const s=i+1;let a=zero();for(let r=1;r<=s;r++)a=add(a,scalar(mult(pow(pi,m-1-s+r),pow(nk,s-r)),bin(L*BigInt(j+1),r)));return a;}));
function det(A){if(!A.length)return one;let s=zero();for(let j=0;j<A.length;j++)s=add(s,scalar(mult(A[0][j],det(A.slice(1).map(r=>r.filter((x,i)=>i!==j)))),j%2?-1n:1n));return s;}
function val(x){let m=Infinity;for(let j=0;j<e;j++)if(x[j]){let y=x[j],v=0;while(y%BigInt(p)===0n){v++;y/=BigInt(p);}m=Math.min(m,v*e+j);}return m;}
const part=[0];for(let r=1;r<=m;r++){const comb=[];function rec(i,a){if(a.length===r){comb.push(a);return;}for(let j=i;j<m;j++)rec(j+1,[...a,j]);}rec(0,[]);let low=Infinity;for(const I of comb)for(const J of comb)low=Math.min(low,val(det(I.map(i=>J.map(j=>T[i][j])))));part.push(low-m*r);}
return part.slice(1).map((x,i)=>x-part[i]);
};
let n=0;
for(const p of [2,3,5])for(const s of [1,2,3])for(const k of [s,s+1,s+2]){
 const e=(p-1)*p**(s-1),alpha=e*k;
 const a=run(p,s,k,p,bin);
 let v;
 if(p===2)v=s===1?[alpha-e,2*alpha-e]:[alpha-1-e,2*alpha+e-1];
 else v=[s===1?alpha-e:alpha-1-e,s===1?2*alpha-e:2*alpha-(p-2),
   ...Array.from({length:p-3},(_,i)=>(i+3)*alpha),p*alpha+e-1];
 if(a.join()!==v.join())throw Error([p,s,k,a,v]);n++;
}
if(n!==27)throw Error(n);
```

The lesson for the precision audit is that the two possible terms of *one marked minor* distinguish order-p from higher p-power branches. A formula for the total determinant, or valuation of the geometric denominator alone, does not replace that check. No global height bound or absolute-shtuka definition follows.
