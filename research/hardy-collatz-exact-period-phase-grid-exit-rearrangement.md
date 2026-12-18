# The cycle's own phase grid charges exit crowding

Combining [the primitive terminal count](https://github.com/eliottcassidy2000/math/blob/3759a0b75c37a540c56bd7988eb7120ce82ebb60/research/hardy-collatz-reverse-itinerary-primitive-mod-three-budget.md) and [the phase/reciprocal budget](https://github.com/eliottcassidy2000/math/blob/88786b7f3ce9928b6b479f52027cb188b6dfadbd/research/riemann-collatz-primitive-reverse-rotation-joint-quota.md), every allowed nontrivial positive cycle on Banthia's stated inputs has at least **122,394,233,720,137** distinct odd sites at or above twice its minimum. The new feature is an exact-period phase grid and a quadratic cost for crowded exit phases. This is still a condition on shape, not a proof of convergence.

## A single grid for the whole period

For a cycle of k odd sites and h halvings, let m be its least odd site, write δ=(h log 2−k log 3)/log 2, and set θ_i={log₂(x_i/m)}. Put E_i=Σ_{j<i} log₂(1+1/(3x_j)). Then θ_i is congruent mod 1 to i h/k + (E_i−iδ/k), and E_k=δ. The real errors E_i−iδ/k lie in **one interval of length at most δ**: for i≥j, E_i−E_j∈[0,δ], so the difference of the two centered errors has absolute value at most δ.

The phases i h/k form a uniform q-point grid repeated g times, with g=gcd(h,k) and q=k/g. An arc J can catch only reference grid points in an arc enlarged by total length δ (after a common translation). Therefore its population is at most `k|J|+g+kδ`. The same bound gives the absolute discrepancy by complement. On all 447 rows the integer bound B=ceil(g+kδ) calculated from rational log intervals is at most 808. This statement controls actual whole-period phase populations, not only the mean. In the unimodular chart g=gcd(u,v).

## Charged exits cannot all hug the cheap edge

Let s count odd sites ≥2m and e≤s count exits from the first band. By integrating arc counts for f(θ)=2^(-θ), whose range has length 1/2, the total f is at most k/(2 log 2)+B/2. The exact replay below bounds this by Ck with C=0.721347520446 for every listed row.

For a site outside the first band, m/x is at most f/2; subtract at least 1/4. An exit image is in [2m,3m), because its preceding in-band odd site uses one halving and is at most 2m−1. Its phase θ is at most a=log₂(3/2), and its loss relative to f is at least f/2≥1/3+(log 2)(a−θ)/3. The count within distance z of a on the left is at most kz+B. Hence the e exit images have total distance from a at least (e−B)_+²/(2k), by integrating max(0,e−B−kz). Since log 2/6>1/9, this proves the reciprocal budget
`3mΔ < Ck−s/4−e/12−(e−B)_+²/(9k)`.

With the primitive terminal count, multiply by 3^(r+2)Δ to eliminate m. Replace Δ by the certified lower bound D/S; if the multiplied population surplus is negative the relaxed inequality is automatic. In the checked r range satisfying 3^(r+2) rD/S≥11/36, substituting e=s weakens the condition: the right-minus-left difference increases with e since the derivative costs at most 1/12+2/9. The remaining condition in s is monotone in the tested range, as its quadratic debit derivative costs at most 1/3+2/9 and the other guard bounds the linear gain. This gives an exact integer binary search. The separate [logarithmic tail](https://github.com/eliottcassidy2000/math/blob/3759a0b75c37a540c56bd7988eb7120ce82ebb60/research/hardy-collatz-reverse-itinerary-primitive-mod-three-budget.md) already exceeds 139 trillion high sites and therefore preserves the new global quota.

```javascript
const S=10n**65n;
function logI(d){let x=0n;for(let j=0n;j<70n;j++)x+=2n*S/((2n*j+1n)*d**(2n*j+1n));const den=141n*d**139n*(d*d-1n);return [x,x+70n+(2n*S+den-1n)/den]}
const [lo2,hi2]=logI(3n),[lo3,hi3]=logI(2n);
const p=766512153894657n,q=483615324366283n,P=6815479227973696n,Q=4300088629776831n,N=P+Q,M=p+q,cap=200000000000000000n;
const H=1000000000000n,C=721347520446n;const gcd=(a,b)=>b===0n?a:gcd(b,a%b);
let best=null,fraction=null,count=0,first=[],maxB=0n;
for(let u=1n;N*u<=cap;u++)for(let v=0n;N*u+M*v<=cap;v++){
 const k=Q*u+q*v,h=P*u+p*v,z=N*u+M*v,D=h*lo2-k*hi3,Dhi=h*hi2-k*lo3;
 if(D<=0n){if(Dhi>=0n)throw Error('sign precision');continue}
 const B=gcd(u,v)+(k*Dhi+lo2-1n)/lo2;
 if(2n*C*k*lo2<=H*(k*S+B*lo2))throw Error('mean bound');
 if(B>maxB)maxB=B;
 let low=0n,which=0n;
 for(let r=0n;r<=100n;r++){
  const E=3n**(r+2n)*D;
  if(36n*r*E<11n*S||9n*(r+1n)*E<=5n*S)continue;
  function ok(s){
   const x=s>B?s-B:0n;
   return 3n*k*H*E*(3n*k-3n*(r+1n)*s-4n*(r+1n)) < S*(9n*C*k*k-3n*H*k*s-H*x*x)
  }
  let l=0n,t=k;while(l<t){const m=(l+t)>>1n;if(ok(m))t=m;else l=m+1n}
  if(l>low){low=l;which=r}
 }
 if(best===null||low<best[1])best=[z,low,which];
 if(fraction===null||low*fraction[2]<fraction[1]*k)fraction=[z,low,k,which];
 if(z<2n*N)first.push([z,low,which]);count++;
}
if(count!==447)throw Error(count);
return JSON.parse(JSON.stringify({count,best,fraction,first,maxB},(_,v)=>typeof v==='bigint'?v.toString():v));
```
