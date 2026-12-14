# Four optimal hole certificates at mean two, and their exact switch

This refines the [two-sided Poisson(2) moment bounds](https://github.com/eliottcassidy2000/math/commit/9c9824d25533c24d2b6b7ecdcaa2d396a9b4c81c). For degree d≥4, maximize the degree-d **minorant** bound if d is odd, or minimize the degree-d **majorant** bound if d is even. These are for the atom at zero on the nonnegative integers, with moments through order d.

**Classification.** At Poisson mean exactly 2 the entire optimal dual face is a quadrilateral. Its four vertices are the normalized root polynomials with fixed positive roots
```
S = {1,…,d−4} ∪ {d−2,d+1}
```
and one more root A from {d−3,d−1} and B from {d,d+2}. For means sufficiently close to but below 2, the sharp certificate is the vertex with both A and B low; just above 2 it is the vertex with both high. The comparison between these four vertex expectations has this direction for **every** positive mean on either side; the sharpness among all polynomials is asserted only in a neighborhood, where the selected matching moment law is nonnegative. It is not a conjecture on the actual Hofstadter moments.

## The quadrilateral

The exact mean-two moment law is positive at 0 and precisely at the positive nodes S (the two zero weights are d−3 and d). Equality therefore forces P(0)=1 and P(s)=0 for every s∈S. Write P=FQ with F=product_(s∈S)(1−x/s) and Q(0)=1 of degree at most two. Relative to the needed sign (positive for even d, negative for odd), F has the correct sign at d−3 and all integers ≥d+2, and the opposite sign at d−1 and d. Thus the conditions on Q reduce to
```
Q(d−3)≥0,  Q(d−1)≤0,  Q(d)≤0,  Q(d+2)≥0.
```
They force positive quadratic coefficient: the earlier secant is nonpositive and the later secant nonnegative, incompatible with a negative quadratic coefficient or a nonconstant linear polynomial. The tail ≥d+2 follows from convexity. These four half-planes bound a polygon, since an unbounded direction a x²+b x would require the linear function a x+b to have signs +,−,−,+ at the four increasing positive x and hence to vanish identically. Intersecting pairs shows the four feasible vertices are exactly the quadratics (1−x/A)(1−x/B) from the statement: the other two intersections put one of the required nonpositive points outside the two roots. Conversely all four polynomials satisfy the sign requirements and are optimal by support matching.

## Why the two coordinates switch together

Move one optional root low to high. The change in P is a positive constant times x times the common root polynomial. Under Poisson mean λ, the first consecutive roots can be pulled out using E[(C)_k f(C)]=λ^k E[f(C+k)] with k=d−3. The remaining cubic, up to a positive constant and the sign (−1)^(d−1), has roots:

| Root moved | Other optional choice | Shifted cubic roots | Cubic expectation |
|---|---|---|---|
| A | B=d | 1,3,4 | (λ−2)(λ²−3λ+6) |
| A | B=d+2 | 1,4,5 | (λ−2)(λ²−5λ+10) |
| B | A=d−3 | 0,1,4 | (λ−2)λ² |
| B | A=d−1 | 1,2,4 | (λ−2)(λ²−2λ+4) |

The additional factor λ^(d−3) is positive. Thus above 2 a shift decreases each even-degree majorant expectation and increases each odd-degree minorant expectation. Below 2 both directions reverse.

For sharpness near 2, take the unique moment-matching signed law on zero plus the d roots of that selected vertex. Its weights on {0}∪S stay positive by continuity. For either of the remaining two weights, compare to the neighboring vertex that changes just that root. The difference of the two dual polynomials vanishes at all nodes of the selected support except the removed root. Consequently the expectation difference equals its weight times the neighbor's value there. The sign comparison just proved ensures each such weight is positive on the appropriate side of 2. The law is therefore feasible sufficiently near 2; equality on its support proves the claimed optimum.

## Connection to the stopped Hofstadter band

In the [exact finite occupancy LP](https://github.com/eliottcassidy2000/math/commit/9c9824d25533c24d2b6b7ecdcaa2d396a9b4c81c), the measured seven-moment lower support and eight-moment upper support each happen to choose both high roots, in this same band with mean slightly above 2. This is an exact observation about the *optimal supports* in those two finite computations. The empirical moments need not equal Poisson moments, and the argument says nothing about late first visits or global legality.

The following exact integer checks test positivity of all contact weights at 1.99 and 2.01 for degrees 4–28. Moments are scaled by the appropriate power of the mean denominator; no floating-point sign tests are used. This finite check is not used to prove the local-neighborhood theorem.

```js
function C(n,k){let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a;}
function moments(d,p,q){const a=[1n];for(let j=0;j<d;j++){let x=0n;for(let i=0;i<=j;i++)x+=C(j,i)*a[i]*q**BigInt(j-i);a.push(p*x);}return a;}
function exp(roots,m,q){let a=[1n];for(const r of roots){const b=Array(a.length+1).fill(0n);a.forEach((v,i)=>{b[i]-=BigInt(r)*v;b[i+1]+=v;});a=b;}const d=m.length-1;return a.reduce((v,c,i)=>v+c*m[i]*q**BigInt(d-i),0n);}
function cells(d,dir){return [0,...Array.from({length:d-4},(_,i)=>i+1),d-2,d+1,dir?d-1:d-3,dir?d+2:d].sort((a,b)=>a-b);}
function sign(x){return Number(x>0n)-Number(x<0n);}
let checked=0;
for(let d=4;d<=28;d++)for(const [p,q,dir] of [[199n,100n,0],[201n,100n,1]]) {
 const V=cells(d,dir),m=moments(d,p,q);
 for(const v of V){
  const R=V.filter(x=>x!==v),D=R.reduce((a,x)=>a*BigInt(v-x),1n);
  if(sign(exp(R,m,q))*sign(D)!==1)throw Error([d,p.toString(),v]);
  checked++;
 }
}
if(checked!==850)throw Error(checked);
```
