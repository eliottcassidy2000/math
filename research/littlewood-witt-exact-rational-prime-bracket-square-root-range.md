# Explicit two-prime search for every depth-three offset up to the square-root scale

At depth three, set e=2v+k, k≥1, with v,k integers. For **v≥6k²** the real continuation of A_p/R_p is strictly decreasing to its unique minimizer p* and strictly increasing thereafter on p>0. More precisely
```
(4v+2)/k < p* < (4v+3)/k .
```
So compare the largest prime at most (4v+2)/k with the smallest prime strictly above (4v+2)/k. If the center is itself prime, put it on the lower side. No positive integer lies strictly between the displayed rational endpoints, and the strict upper sign excludes the upper endpoint even when integral.

This gives a concrete uniform range for the [first-rung certificate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d4ddb68e5c888924a1db82309d8981506123eacb/sources/effective-ridout-first-rung-exact-two-prime-compiler.md) and a strict rounding interval strengthening the [fixed-offset half-step center](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b49199367fbd8c0dd109b75b82092cf1780f08f0/sources/ramanujan-ridout-two-prime-bracket-and-half-step-center.md). The [growing-offset asymptotic](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e787c843b4ddc4dc5d4effa9180947e376a94a9b/sources/effective-ridout-moving-midpoint-two-neighbor-prime-test.md) has a wider range but does not specify the neighbors by this rational center. The [all-cutoff two-prime result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d4bb5c581d56432909c7a7ca008115290c172234/sources/effective-ridout-depth-three-all-cutoff-two-prime-bracket.md) guarantees bracketing of a real optimizer without this range restriction. The new point here is to locate the two prime candidates immediately from a rational number, without solving for the optimizer. This result concerns only the count, not global specialization.

## Certificate

Use the [exact quartics](https://github.com/eliottcassidy2000/math/blob/2e3f0fc020ca9a24b4e7dbf01b1d07c383b52267/research/littlewood-witt-depth-three-moving-worst-prime-at-lower-cutoff.md) a=12A and r=12R, and D=a′r−ar′. Every coefficient of r is positive: in particular its quadratic block is (q+1)(e−q)(6q+10) after scaling. The constant coefficient of D is zero because a_1=e a_0/2 and r_1=e r_0/2. The remaining coefficients have signs −,−,−,−,−,+ in ascending order; D takes negative and positive signs at the two claimed bounds. Thus dividing D by p⁶ gives a strictly increasing function, and the ratio is minimized exactly at the unique root.

The verifier substitutes k=1+i and v=6k²+t. It checks the full bivariate Newton coefficient arrays in binom(i,a)binom(t,b), not just signs on a grid. Each row aggregate is of total degree at most four in q,e; summing adds at most one, so each D coefficient has total degree ≤10 in v,k. After multiplying the boundary evaluations by k⁶ and substituting v, the degrees are ≤32 in i and ≤16 in t (each boundary monomial contributes at most a further 12 in i and 6 in t). All coordinates i,t are nonnegative integers. Apart from zeros, each Newton coefficient has the indicated sign, with a strict constant for every test. This gives an infinite certificate, not a numerical prime search.

```js
function der(a,r){let d=Array(7).fill(0n);for(let i=0;i<5;i++)for(let j=0;j<5;j++)if(i!==j)d[i+j-1]+=BigInt(i-j)*a[i]*r[j];return d;}
function diff(y){let a=[];while(y.length){a.push(y[0]);y=y.slice(1).map((x,j)=>x-y[j]);}return a;}
function choose(n,k){let x=1n;for(let j=1;j<=k;j++)x=x*(n-BigInt(j)+1n)/BigInt(j);return x;}
function fast(e,v){e=BigInt(e);v=BigInt(v);let tab=[];
for(let q=0n;q<5n;q++){const n=e-q,y=n-1n;
 const B=[-12n,-6n*e,10n-3n*q*y,3n*(e+1n),3n*q*y+3n*e-1n];
 tab.push([12n,6n*e,3n*q*n,0n,0n].map((z,j)=>(q+1n)*((n+1n)*z+n*B[j])));}
return [e+1n,v].map(N=>Array.from({length:5},(_,j)=>diff(tab.map(row=>row[j])).reduce((s,x,i)=>s+x*choose(N,i+1),0n)));}
const expected=[[195,0,366],[0,210,351],[49,0,512],[64,0,497],
                [64,0,497],[81,0,480],[100,0,461],[0,90,471]];
function sample(k,t,h){
 const v=6*k*k+t, d=der(...fast(2*v+k,v));
 if(d[0]!==0n)throw Error("constant");
 if(h>0)return d[h];
 const u=BigInt(4*v+2+(h===0?1:0));
 return d.reduce((s,x,i)=>s+x*u**BigInt(i)*BigInt(k)**BigInt(6-i),0n);
}
for(let h=-1;h<=6;h++){
 const rows=Array.from({length:33},(_,i)=>diff(Array.from({length:17},(_,t)=>sample(i+1,t,h))));
 const coefficients=Array.from({length:17},(_,j)=>diff(rows.map(row=>row[j]))).flat();
 const counts=[coefficients.filter(x=>x<0n).length,coefficients.filter(x=>x>0n).length,coefficients.filter(x=>x===0n).length];
 if(String(counts)!==String(expected[h+1]))throw Error("mixed Newton signs");
 if((h===0||h===6?1n:-1n)*coefficients[0]<=0n)throw Error("strict constant");
}
```
