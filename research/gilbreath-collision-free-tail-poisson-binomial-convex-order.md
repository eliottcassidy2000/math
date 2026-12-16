# Collision-free wheel thinning makes an exact Poisson-binomial count

**Proved.** Conditional on a fixed set of m live addresses and a collision-free tail of endpoint-compatible primes, the number of addresses surviving that tail has exactly the distribution of a sum of m **independent, not necessarily identically distributed** Bernoulli variables. This is a representation of the count only; the actual deletion indicators of the named addresses are not independent.

Start from the [exact marked-to-count thinning law](https://github.com/eliottcassidy2000/math/blob/fb19bc929a48669b641ede4a73b6d555da2060a8/research/gilbreath-shift-thirty-weighted-cap83-and-exact-tail-thinning.md) and the [named joint-residue atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/17afea4e749118157216e82a3f6407ad4314f30e/abstract-concepts/gilbreath-shift-thirty-joint-residue-weights.md). Write a for the number of allowed classes at the next prime. The count j loses one with probability j/a. The probability generating polynomial P therefore becomes
```
P(z) + (1-z) P'(z)/a.
```
This one-step operator preserves real nonpositive roots whenever a is at least the degree. For a polynomial of degree k with distinct strictly negative roots, the transformed values at consecutive roots alternate, since their signs are those of P' there. That gives k−1 negative roots between them. If a>k, the leading coefficient is multiplied by 1−k/a, so the sign at negative infinity forces one more root to the left. At a=k the degree drops by one and these k−1 roots exhaust it. Repeated roots and zero roots follow by limits, or by factoring repeated factors. The polynomial starts at z^m. Nonnegative coefficients and value one at z=1 now factor it into m normalized linear Bernoulli factors (padding with identically zero Bernoullis as needed).

## Two consequences for scoring a wheel

Put p=product of (1−1/a) and q=product of (1−2/a), with products over the collision-free bank. If p_i are the independent Bernoulli parameters in the count representation, their mean is p and the exact variance deficit relative to Binomial(m,p) is
```
sum_i (p_i-p)^2 = m(m-1)(p^2-q).
```
This follows from the first two factorial moments of the original thinning. The formula is trivial for m=1.

The binomial **dominates in convex order**, not merely in variance. Averaging two Bernoulli parameters transfers probability from the middle count to the two extremes; for fixed total of the remaining variables, this increases the expectation of every convex function. Repeated averaging converges to the binomial with the same mean. In particular the binomial upper-bounds complete clearance (also immediate from the product of 1−p_i and AM–GM). For total variation, one averaging step changes the two-parameter law by at most (p_i−p_j)^2/2, even after convolution with the other factors. That is exactly the drop in the displayed sum of squares. Telescoping shows that the same variance deficit is an upper bound on total variation. This can be used alongside, not instead of, the elementary prime-by-prime coupling bound.

In the published cap-83 leading row, taking its 39 addresses as fixed and applying just the 253 collision-free primes gives clearance about **1.0471×10⁻²³**, versus **2.8599×10⁻²²** in the matched binomial: roughly a 27-fold overestimate despite total variation only about 0.0161. The variance bound here is about 0.4952 versus 0.9046 from the previous coupling. This numerical comparison intentionally does not first sample the active primes; conditional on an active-prime history, apply the theorem with that history's remaining count. An unconditional mixture need not have real roots: a protected endpoint and three equal legal live residues at a single prime with two allowed classes already give (1+z³)/2.

```js
const E=[0,30,62,99,137,167,215,245,275,305,335],s=69797929287393764063439298823113n;
const ps=Array.from({length:2010},(_,i)=>i+2).filter(n=>n>2&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,j)=>j+2).every(d=>n%d));
const R=Array.from({length:334},(_,i)=>i+1).filter(x=>!E.includes(x)&&ps.filter(p=>p<=83).every(p=>(s+2n*BigInt(x))%BigInt(p)));
const P=ps.filter(p=>p>83);
const at=p=>{const W=new Set(E.map(e=>e%p));const B=new Map();for(const x of R){const r=x%p;if(!B.has(r))B.set(r,[]);B.get(r).push(x);}
 return [p,W,B];};
const F=P.map(at), bad=(x,W,B,p)=>W.has(x%p)||B.get(x%p).length>1;
const Q=F.filter(([p,W,B])=>!R.some(x=>bad(x,W,B,p))).map(([p,W])=>p-W.size);
if(R.length!==39||Q.length!==253)throw Error("leading wheel row");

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
const stats=compare(39,Q);
if(Math.abs(stats.p-.7197157456146278)>1e-12 ||
 Math.abs(stats.actual/1.0470607205201755e-23-1)>1e-10 ||
 Math.abs(stats.tv-.016101837801532577)>1e-12)throw Error("tail");
```

This is an exact statement about endpoint-compatible CRT classes, not a model for prime occurrence or a new prime packet.
