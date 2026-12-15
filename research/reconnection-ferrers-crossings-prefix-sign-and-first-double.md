# The first double Ferrers concentration collision uses seventeen draws

The [explicit rational and quadratic Ferrers families](https://github.com/eliottcassidy2000/math/blob/9ffbd2e0678ea53c15a6494f932cf8db1d1041f8/research/reconnection-ferrers-collisions-every-rational-concentration.md) give one crossing. A pair with **two distinct positive crossings** first occurs at 17 draws among unrestricted occupancy shapes. The unique unordered pair at that size is (7,7,1,1,1) versus (9,3,3,2). After cancelling common factors the residual difference is −x⁴−2x³+41x²+50x−112. It is negative at 1, positive at 2 and 5, and negative at 8, so the crossings lie in (1,2) and (5,8).

## A crossing bound in Ferrers prefix coordinates

Let d_j be the difference between the multiplicities of the factor x+j in the two occupancy products. The total number of draws is equal, so Σ_j d_j=0. Let S_j=Σ_(i≤j)d_i, with S(t)=S_j on [j,j+1); omit zero entries when counting its sign changes s. Then
```
log(F_μ(x)/F_ν(x)) = −integral_0^∞ S(t)/(x+t) dt.
```
This is summation by parts. For distinct shapes the ratio is not identically one. The number of positive zeros, **including multiplicities**, is at most s. If there were s+1 zero conditions, their kernels 1/(t+x_i) and, for repeated zeros, successive powers from differentiating would each integrate to zero against S. With denominator the product of those s+1 linear factors, partial fractions show that every numerator of degree at most s gives a rational function in the span of those kernels. Choose a numerator with one simple root at each sign-change cut of S (in a zero gap if necessary), with the overall sign chosen so the product with S is nonnegative. It is strictly positive on an interval, so cannot integrate to zero. This proves the bound, including for roots of multiplicity greater than one.

For the displayed pair the nonzero prefix signs run +, then −, then +. To certify the minimum draw count, the replay skips all pairs with fewer than two prefix changes, then counts positive roots of the remaining residual differences by a Sturm chain with exact integer pseudo-remainders. All rescalings in each remainder are positive; the subsequent sign reversal makes the next Sturm term. At zero use the right-hand limit. There are 149 candidates at 16 draws and 313 at 17; zero up through 16 have two distinct positive roots, and precisely one of the 313 at 17 has two. The bound handles multiplicities but the census counts distinct concentrations only. This concerns terminal likelihood shape ambiguity, not an asymptotic detection gap.

## Replay

```js
function replay(){
function parts(n,m=n,p=[]){if(!n)return [p];let A=[];for(let i=Math.min(m,n);i>=1;i--)A.push(...parts(n-i,i,[...p,i]));return A;}
const sv=(xs)=>{let a=0,s=0;for(let x of xs)if(x){const y=x>0?1:-1;if(s&&s!==y)a++;s=y;}return a;};
const trim=a=>{while(a.length&&a.at(-1)===0n)a.pop();return a;};
const abs=a=>a<0n?-a:a,gcd=(a,b)=>b?gcd(b,a%b):abs(a);
const primitive=a=>{let g=a.reduce((g,x)=>gcd(g,x),0n);return g?a.map(x=>x/g):a;};
function diff(U,V,n){
 let a=Array(n).fill(0),b=Array(n).fill(0);
 for(let k of U)for(let j=0;j<k;j++)a[j]++;
 for(let k of V)for(let j=0;j<k;j++)b[j]++;
 const d=a.map((x,i)=>x-b[i]);let s=0,P=d.map(x=>s+=x);if(sv(P)<2)return null;
 function mult(d,sgn){let r=[1n];for(let j=0;j<n;j++)for(let k=0;k<sgn*d[j];k++){
    let t=Array(r.length+1).fill(0n);for(let i=0;i<r.length;i++){t[i]+=BigInt(j)*r[i];t[i+1]+=r[i];}r=t;
 }return r;}
 const r=mult(d,1),t=mult(d,-1);return trim(r.map((x,i)=>x-t[i]));
}
function roots(a){
 let b=trim(a.slice(1).map((x,i)=>BigInt(i+1)*x));
 const A=[a.find(x=>x!==0n)],B=[a.at(-1)];
 while(b.length){
  A.push(b.find(x=>x!==0n));B.push(b.at(-1));
  let c=a.slice();while(c.length>=b.length){
   const l=b.at(-1),h=c.at(-1),o=c.length-b.length;c=c.map(x=>x*abs(l));
   for(let i=0;i<b.length;i++)c[i+o]-=h*(l>0n?1n:-1n)*b[i];
   c=primitive(trim(c));
  }a=b;b=c.map(x=>-x);
 }
 return sv(A)-sv(B);
}
const out=[];let first=null;
for(let n=1;n<=17;n++){let P=parts(n),checks=0,hit=0;for(let i=0;i<P.length;i++)for(let j=0;j<i;j++){const D=diff(P[i],P[j],n);if(!D)continue;checks++;if(roots(D)>=2){hit++;if(!first)first=[n,P[i],P[j],D.map(String)];}}out.push([n,checks,hit]);}
if(out.slice(0,16).some(x=>x[2])||out[16][2]!==1||first[3].join()!=='-112,50,41,-2,-1')throw Error('census');
return {out,first};
}
console.log(replay());
```
