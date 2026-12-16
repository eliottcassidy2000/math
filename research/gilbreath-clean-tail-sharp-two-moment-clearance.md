# Sharp complete-clearance bound from two clean-tail moments

**Proved (conditional CRT count).** Take a fixed number m>=2 of unresolved sites followed only by collision-free primes. By the [Poisson-binomial representation](https://github.com/eliottcassidy2000/math/blob/d6afc00f1153a85a5012fa4281a54839c30c3f18/research/gilbreath-collision-free-tail-poisson-binomial-convex-order.md), the count law has independent Bernoulli parameters. Let their complementary parameters be x_1,...,x_m; the probability of complete clearance is their product. The first two count moments specify their mean q and unnormalized dispersion V=sum (x_i−q)^2. The cap below is optimal among **all** Poisson-binomial laws with those two moments, without asserting that an optimizing law arises from a prime wheel. This complements the [weighted birthday estimate](https://github.com/eliottcassidy2000/math/blob/6d46be409d7b41cbb732068c326e74994ede701a/research/gilbreath-collision-free-tail-exact-poisson-binomial.md#a-birthday-factor-for-short-tails), which instead uses every prime weight.

## Exact envelope

Ignore the upper bounds x_i<=1 for a moment, and set
```
b = sqrt((m−1)V/m).
```
Then the sharp upper product is
```
(q+b) (q−b/(m−1))^(m−1).
```
The maximizing vector has one large coordinate and m−1 equal small coordinates. If q+b<=1, it is already a legitimate probability vector.

For the general capped envelope, try the number r of coordinates fixed at one. After removing those, put k=m−r, and subtract r from each of the original sum and sum of squares:
```
u = (m q−r)/k,
T = m q²+V−r−k u².
```
Try the same one-large formula at (k,u,T), retaining it only when its coordinates lie in [0,1]. For k=1 test T=0; include the all-one case separately. The maximum of these candidates is the exact upper envelope. If no strictly positive candidate exists, the optimum is zero. As a boundary control, with m=3, q=0.7 and V=0.26, the uncapped value is not feasible; the capped optimizer is (1,0.8,0.3), giving product 0.24.

## Why the larger value cannot repeat

The feasible set is compact. If its maximum product is positive, ignore the coordinates equal to one in the capped case and optimize the sum of logarithms on the remaining open coordinates. Unless they are all equal, the sum and squared-sum constraints have independent gradients. The multiplier equation 1/x=lambda+2 mu x limits the remaining coordinates to two values s<t. Subtracting the equations gives 2 mu=−1/(st). If two interior coordinates equal t, their difference direction is tangent to both constraints. The constrained second variation in that direction is positive, since the diagonal term is −1/t²+1/(st)>0. This contradicts a maximum. Thus there is just one large interior coordinate; solving the two moments gives the formula, including its equal-coordinate limit. The same argument with no fixed coordinates proves the uncapped envelope.

## The 39-site row

For the [published cap-83 row](https://github.com/eliottcassidy2000/math/blob/fb19bc929a48669b641ede4a73b6d555da2060a8/research/gilbreath-shift-thirty-weighted-cap83-and-exact-tail-thinning.md), condition on those 39 sites and apply only the 253 clean primes. The matched binomial gives about 2.85989e−22; **the sharp two-moment upper bound is 7.66862e−23**, a 3.73-fold tightening. Exact count recursion gives 1.04706e−23. The two moments substantially reduce the binomial estimate but still leave a 7.32-fold gap to the exact tail, so they do not determine the rare event. This also illustrates the [named-residue atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/17afea4e749118157216e82a3f6407ad4314f30e/abstract-concepts/gilbreath-shift-thirty-joint-residue-weights.md) distinction between a small summary and the named joint law.

```js
const E=[0,30,62,99,137,167,215,245,275,305,335],s=69797929287393764063439298823113n;
const ps=Array.from({length:2010},(_,i)=>i+2).filter(n=>n>2&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,j)=>j+2).every(d=>n%d));
const R=Array.from({length:334},(_,i)=>i+1).filter(x=>!E.includes(x)&&ps.filter(p=>p<=83).every(p=>(s+2n*BigInt(x))%BigInt(p)));
const P=ps.filter(p=>p>83);
const at=p=>{const W=new Set(E.map(e=>e%p));const B=new Map();for(const x of R){const r=x%p;if(!B.has(r))B.set(r,[]);B.get(r).push(x);}
 return [p,W,B];};
const F=P.map(at), bad=(x,W,B,p)=>W.has(x%p)||B.get(x%p).length>1;

function compare(m,Q){
 let V=Array(m+1).fill(0);V[m]=1;let p=1,q=1,old=0;
 for(const a of Q){
  const W=Array(m+1).fill(0);
  for(let j=0;j<=m;j++){
   W[j]+=V[j]*(1-j/a);if(j)W[j-1]+=V[j]*j/a;
  }
  V=W;p*=1-1/a;q*=1-2/a;old+=m/a*(1-(1-1/a)**(m-1));
 }
 let tv=0;let x=(1-p)**m;
 for(let j=0;j<=m;j++){
  tv+=Math.abs(x-V[j])/2;x*=((m-j)/(j+1))*p/(1-p);
 }
 return {p,actual:V[0],binomial:(1-p)**m,deficit:m*(m-1)*(p*p-q),old,tv};
}

function capMaximum(m,q,V){
 const s=m*q,s2=m*q*q+V;
 let best=0,X=null;
 for(let r=0;r<m;r++){
  const k=m-r,u=(s-r)/k,t=s2-r-k*u*u;
  if(t< -1e-11)continue;
  const b=Math.sqrt(Math.max(0,t)*(k-1)/k),x=u+b,y=k>1?u-b/(k-1):1;
  if(k===1&&Math.abs(t)>1e-11)continue;
  if(x>1+1e-11||y<=0||x<=0)continue;
  const f=x*y**(k-1);
  if(f>best){best=f;X={r,x,y};}
 }
 return [best,X];
}
const Q=F.filter(([p,W,B])=>!R.some(x=>bad(x,W,B,p))).map(([p,W])=>p-W.size);
const r=compare(39,Q),[upper,X]=capMaximum(39,1-r.p,r.deficit);
if(Q.length!==253||X.r!==0||Math.abs(upper/7.668620626087035e-23-1)>1e-9)
 throw Error("wheel");
const [capped,c]=capMaximum(3,.7,.26);
if(c.r!==1||Math.abs(capped-.24)>1e-12)throw Error("box cap");
```

Numbers in the example are floating evaluations of exact finite expressions. The bound is not a statement about actual prime frequency or a new consecutive-prime packet.
