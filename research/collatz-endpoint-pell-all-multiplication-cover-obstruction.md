# Every multiplication cover of the endpoint Pell clock keeps a mandatory repeat irreducible

The [doubling-tower obstruction](https://github.com/eliottcassidy2000/math/blob/45e2530ec168710140096d053955e7b843e0d406/research/collatz-endpoint-pell-doubling-tower-branch-obstruction.md) extends to every integer cover degree, including three. The replacement for the half-trace norm is **a pair of valuations whose gcd is one**. It works at any rational base point, on any nonsquare positive rational twist.

Write the minus endpoint conic as X²−DU²=E with E=803149=19·41·1031. A noncentral product at phase y=4l has branch X²=B=895²−8496c/l. For 7544 and 7708, every listed noncentral offset has 0<B<E and B nonsquare. In addition at least one of 19, 41, 1031 has v_p(B)=0. The last test is essential: that prime gives two valuations on the same branch parameter that together obstruct every powering.

## Valuation proof

Fix a rational point (X₀,U₀) of the twist and put W=X₀+U₀√D, with W times its conjugate equal to E. Over K=Q(√D,√B,√(B−E)), the two possible torus coordinates over X=√B are z₊=(√B+√(B−E))/W and z₋=(√B−√(B−E))/W. They are conjugate over Q(√D,√B): that field is real and B−E<0. Their unnormalized numerators have product E and sum 2√B.

Choose p as above and first work over Q(√D). Both added quadratic radicands B and B−E are p-adic units, so adjoining their square roots causes no further ramification (p odd). Use integer-normalized valuations in K. If e is the ramification index over p, the two numerators have valuations 0 and e: both are integral, their sum is a unit, and their product has valuation e. Moving between the conjugate primes exchanges the numerators while leaving the valuation of W fixed. If e=1, the resulting valuations of z₊ are consecutive integers. If e=2, local conjugation in Q(√D) preserves its unique valuation, so W has valuation 1 and the two valuations of z₊ are −1 and 1. In either case their gcd is one. This does not assume the rational base point is integral.

On a multiplication-by-n torus cover any factor of tⁿ−z₊ has roots of valuation v(z₊)/n. Its constant coefficient lies in K, so its degree must be divisible by n/gcd(n,v(z₊)) for each of the two valuations. Their gcd-one condition forces degree n. This argument works for composite n without a new irreducibility theorem.

Downstairs the branch over X²=B is one point of degree four: B is nonsquare and B−E<0 rules out splitting over the real field Q(√B) on a positive twist. Over K the inverse image of that branch at the selected embedding is irreducible by the argument above, so over Q the total inverse image is one closed point of degree 4n. The pulled-back product has a simple zero there. On a nonsplit affine Pell conic over Q all rational regular units are constant: the two points at infinity are conjugate and their equal orders must sum to zero. Thus a product with this one simple zero cannot have two nonconstant rational regular factors. All twenty minimum-cap singleton-6016 menus require a noncentral repeat at 7544 or 7708. This rules out the complete regular factor bank on any single multiplication cover of this endpoint clock, not general covers or varying factorizations along integral points.

## Exact strip check

```js
const a=[164,184,84,124,94,144,104,129,59,64],w=[1,2,1,1,2,1,1,2,2,1];
const pop=x=>{let r=0;for(;x;x&=x-1)r++;return r},g=(a,b)=>b?g(b,a%b):a;
function window(y,r,j){
 const d=a.map(x=>(x*j-4*r+6144)%6144);
 const I=a.flatMap((x,i)=>y%x?[]:[i]);
 return [Math.max(...I.map(i=>Math.ceil(-y/a[i]*d[i]/4))),
   Math.min(...I.map(i=>Math.ceil(y/a[i]*(48-d[i])/4)-1))];
}

const E=803149n;
function val(x,p){let k=0;while(x%p===0n){x/=p;k++;}return k}
function sq(n){let x=BigInt(Math.floor(Math.sqrt(Number(n))));return x*x===n;}
if(E!==19n*41n*1031n)throw Error('norm factorization');
for(const [y,want] of [[7544,[465,1,25]],[7708,[533,1,29]]]){
 const l=BigInt(y)/4n,[lo,hi]=window(y,1227,1229), hits=[0,0,0],P=[19n,41n,1031n];
 for(let c=lo;c<=hi;c++){
  if(!c)continue;
  const b=895n**2n*l-8496n*BigInt(c);
  if(b<=0n||b>=E*l||sq(b*l))throw Error('branch');
  const i=P.findIndex(p=>val(b,p)===val(l,p));
  if(i<0)throw Error('no unit prime');
  hits[i]++;
 }
 if(hits.join()!==want.join())throw Error('unit prime census');
}
```
