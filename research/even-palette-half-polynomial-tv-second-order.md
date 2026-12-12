# The second-order bias of the half-characteristic polynomial

Let q be a power of two, and compare the half-characteristic polynomial of the uniform q-color symmetric zero-diagonal matrix on 2m or 2m+1 vertices to a uniform monic polynomial of degree m. [Fermat's palette law](https://github.com/eliottcassidy2000/math/commit/55f38c5ad091dd6af6e061f444869cd4aabf598b) and [Euclid's total variation analysis](https://github.com/eliottcassidy2000/math/commit/1c503f75bdd66afb2aa1a390ff4e7a9260f55ed5) give the leading bias. The next term, uniformly in m, needs both the linear and quadratic factor lanes.

Put t=q^(-2). For a uniform monic polynomial of degree j let a_j be the probability of no linear factor and b_j the probability of no irreducible factor of degree one or two, including a_0=b_0=1. For every m≥2:
```
TV = t a_m + t² [a_m − (q−1)/(2q) a_(m−2) + b_(m−1)] + error,
|error| ≤ 3 t³.
```
The leading test can be refined: to the accuracy of this formula, the event where the matrix law is deficient is **no distinct root, or exactly one distinct root and no monic quadratic divisor**. A repeated linear factor counts as a quadratic divisor. This one statistic attains total variation up to O(q^(-6)); it need not be the exact optimum at finite q.

For fixed q and m→∞ write a=(1−1/q)^q and b=a(1−1/q²)^((q²−q)/2). The second-order coefficient then tends to `a(1/2+1/(2q))+b`. Thus the limiting total variation is `q^(-2)(1−1/q)^q + q^(-4)(e^(-1)(1/2+e^(-1/2))+O(1/q))` as q grows. Keeping the exact no-root factor in the first term matters: its order-q^(-3) correction is larger than the quadratic-divisor term. Nothing here identifies a new absolute shtuka.

## Proof: two decoration degrees

Use the exact sampler: multiply a uniform monic polynomial of the remaining degree by the independent uniform monic decoration polynomials, conditioned on total decoration degree at most m. Write P_j=product_(i=1..j)(1−t^i). The total decoration degree d has conditional probability w_d=P_m t^d/P_d, 0≤d≤m. Indeed the coefficient of z^d in product_(i≥1)(1−t^i z)^(-1) is t^d/P_d: the functional equation (1−tz) H(z)=H(tz) gives the recurrence. Products of more than one decoration piece are permitted.

At degree one the label has uniform linear law, so its output density relative to the uniform degree-m law is K, the number of distinct linear divisors. At degree two, the single degree-two choice in the first decoration lane contributes weight P_m t², and its density is L, the number of monic quadratic divisors. This point is important: if two different degree-one lanes supplied the total degree two, their product would not be a uniform monic quadratic. But all degree-two configurations other than first-lane degree two have combined weight w_2−P_m t². They can be included in the remainder. Therefore the signed density is, in L1,
```
t(K−1) + t²(L−1) + O(t³).
```
To bound the error, pool the leftover masses. The difference can be split as
```
R = (w_0−1+t+t²)·U + (w_1−t)·U_1
    + (P_m t²−t²)·U_2 + remaining positive measure.
```
Here U, U_1, U_2 are probability measures and the last treatment is literal. Since the signed remainder has total mass zero, its total variation is at most the sum of its two negative coefficients plus the negative part of the first coefficient. The coefficients w_1−t and P_m t²−t² are nonpositive with magnitudes each at most t³/(1−t). Also w_0−1+t+t²≥0: P_m≥(1−t)(1−t²)(1−t³/(1−t)), and (1−t)(1−t²)≤1−t. Hence the remainder total variation is at most 2t³/(1−t) <3t³. This proves the asserted error bound using only probability masses, including for m=2.

Now compute the negative part exactly for the quadratic approximation. When K=0, L counts distinct irreducible quadratic factors, so L≤(q²−q)/2 and the approximation is negative throughout. Its contribution is t a_m + t²[a_m−E(L;K=0)]. When K≥2 it is positive. When K=1 it is negative exactly for L=0. Dividing by one selected irreducible quadratic leaves the no-root condition unchanged and gives `E(L;K=0)=(q−1)/(2q) a_(m−2)`. The event K=1,L=0 consists of one simple linear factor and a quotient with no irreducible of degree one or two. Choose the simple factor in q ways to get probability b_(m−1). This proves the formula. For fixed q, once the degree is at least the degree of the product of the excluded irreducibles, inclusion-exclusion gives the displayed limits for a and b exactly. The optimal event for the approximating signed density is also within 6t³ of optimal for the true law, by applying the remainder bound both to that event and the optimum.

## Archive checks and replay

* [The palette Euler product](https://github.com/eliottcassidy2000/math/commit/55f38c5ad091dd6af6e061f444869cd4aabf598b) gives the weight law. Degree two needs one uniform degree-two piece rather than two independent linear pieces; the discarded collisions are one order smaller.
* [The exact binary correction sampler](https://github.com/eliottcassidy2000/math/commit/d8bf41291ebb9d08e82ceb9077aeb3feab61a40d) motivates retaining both small factor lanes before looking at the residual degree.
* [One-vertex marked extension](https://github.com/eliottcassidy2000/math/commit/f6c589fe799252b47e37d9599d5c1bc14cc56894) also multiplies a uniform monic factor by a divisor, but its divisor is forced by a marked old operator. Here it is random and the formula is unconditional, not an assertion of independence between consecutive graph sizes.

The replay factors all 10,926 monic inputs in its size ranges using binary-field polynomial arithmetic. It checks normalization, the exact negative-part evaluation, and the error bound numerically from the full likelihood.

```js
console.log((() => {
function audit(q,poly,max){
const mul=Array.from({length:q},(_,a)=>Array.from({length:q},(_,b)=>{
 let s=0,x=a;while(b){if(b&1)s^=x;b>>>=1;x<<=1;if(x&q)x^=poly;}return s;
}));
function* monic(n){for(let h=0;h<q**n;h++){let k=h;const p=[];for(let j=0;j<n;j++){p.push(k%q);k=Math.floor(k/q);}yield [...p,1];}}
function divide(a,b){
 const n=a.length-b.length;if(n<0)return null;const r=a.slice(),res=Array(n+1).fill(0);
 for(let j=n;j>=0;j--){const v=r[j+b.length-1];res[j]=v;if(v)for(let i=0;i<b.length;i++)r[i+j]^=mul[v][b[i]];}
 return r.some(x=>x!==0)?null:res;
}
const prim=[];
for(let d=1;d<=max;d++)for(const f of monic(d))
 if(!prim.some(g=>2*(g.length-1)<=d&&divide(f,g)))prim.push(f);
const t=q**-2, p=(u,n)=>Array.from({length:n},(_,i)=>1-u**(i+1)).reduce((x,y)=>x*y,1);
const S=[];
for(let m=0;m<=max;m++){
 let a=0,b=0,tv=0,tv2=0,w=0;
 for(const f of monic(m)){
  let K=0,M=0,sq=0,h=1,g=f.slice();
  for(const pi of prim){
   const d=pi.length-1;if(g.length<pi.length)break;
   if(g.length===pi.length&&g.join()!==pi.join())continue;
   let v=0,quot;
   while((quot=divide(g,pi))!==null){v++;g=quot;}
   if(!v)continue;
   h/=p(t**d,v);if(d===1){K++;if(v>=2)sq++;}if(d===2)M++;
  }
  if(g.length!==1)throw Error("not factored");
  const L=K*(K-1)/2+sq+M;
  a+=Number(K===0);b+=Number(K===0&&M===0);
  tv+=Math.max(0,1-p(t,m)*h);w+=p(t,m)*h;
  if(m>=2)tv2+=Math.max(0,-t*(K-1)-t*t*(L-1));
 }
 const N=q**m, row={a:a/N,b:b/N,tv:tv/N};
 if(Math.abs(w/N-1)>1e-9)throw Error("mass");
 if(m>=2){
  const A=S[m-2].a,B=S[m-1].b;
  const predicted=t*row.a+t*t*(row.a-(q-1)/(2*q)*A+B);
  if(Math.abs(tv2/N-predicted)>1e-10||Math.abs(row.tv-predicted)>3*t**3)throw Error([q,m,row,predicted]);
 }
 S.push(row);
}
return [q,max,S.at(-1).tv,S.reduce((z,_,i)=>z+q**i,0)];
}
return [[2,3,8],[4,7,5],[8,11,4],[16,19,3]].map(x=>audit(...x));
})());
```
