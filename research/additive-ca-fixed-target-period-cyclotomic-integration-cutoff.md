# The exact integration multiplier at a fixed target period

For Δx_i=x_(i+1)−x_i over Z/p^s, fix h≥1 and target period d, and write t=v_p(d). The least multiplier guaranteed to solve Δ^h x=y for every d-periodic target is

    p^r,  r = s−1 + min{a≥1 : p^t (p^a−1) ≥ h}.

The same multiplier is necessary for **every** d-periodic target with unit period sum (in particular the single pulse of period d, which has exact least period d). This sharpens the [uniform all-period difference-rule bound](https://github.com/eliottcassidy2000/math/blob/915f8ae3b8012266496f3ef3949ee2f9dfca8b97/05-knowledge/results/periodic_additive_ca_mixed_characteristic_sharp_integration_erdos_20261212.md). The depth threshold at a fixed multiplier p^r is zero if r<s and exactly p^t(p^(r−s+1)−1) otherwise.

## The repeated pulse is the width test

Let R=Z/p^s, w=d p^r, H=X^d−1, and Q=(X^w−1)/H. Encode width-w words in R[X]/(X^w−1), with shift multiplication by X. A repeated d-periodic target is YQ with one-period polynomial Y (either orientation of the period indices works after choosing the shift convention). Put Z=X−1. The integration equation is soluble exactly when, in R[Z]/Z^h,

    YQ ∈ (HQ).

If the period sum Y(1) is a unit, Y−F H is a unit in the truncated ring for every F: its constant term in Z is Y(1). Thus the displayed condition is equivalent to Q=0. Conversely Q=0 suffices for *every* Y, so a unit-sum target is sharp. Prime-to-p factors cannot improve the minimum by the averaging argument in the preceding note.

## The first coefficient that survives mod p^s

Write d=p^t u with u prime to p. Substitute Z'=(1+Z)^u−1; this gives an automorphism of R[Z]/Z^h (its linear coefficient is a unit). Therefore it suffices to use d=p^t. In that case

    Q(1+Z) = ∏_{j=t+1}^{t+r} Φ_(p^j)(1+Z).

Each factor is monic of degree e_j=p^(j−1)(p−1), all other coefficients are divisible by p, and its constant is exactly p. This follows directly by reduction mod p of the geometric series ∑_{i=0}^{p−1} X^(i p^(j−1)), or from the shifted [cyclotomic Eisenstein calculation](https://citeseerx.ist.psu.edu/document?doi=052e78382534028471857780024c3bf4e86e8e0d&repid=rep1&type=pdf#page=8).

If r<s, the constant p^r survives. Otherwise, a monomial contribution must choose at least a=r−s+1 leading terms to have valuation below s. The least degree at which this is possible is D=e_(t+1)+⋯+e_(t+a)=p^t(p^a−1). At degree D, only the smallest a leading terms together with constants from the other factors can contribute below valuation s; its coefficient is p^(s−1) mod p^s. So Q vanishes in the truncated ring exactly when h≤D.

**Depths 23, 24, 25 over Z/25:** for target period 1, the sharp multipliers are 125, 125, 625; for period 5, all three are 125; for period 25, all three are 25. This is an actual width threshold, not an analogy between the three numbers. For a composite modulus, apply the same formula to each primary component and take the product of the sharp prime-power multipliers; a pulse of value one attains all components simultaneously.

This makes a small bridge from the [period-lift dictionary over finite fields](https://github.com/eliottcassidy2000/math/blob/915f8ae3b8012266496f3ef3949ee2f9dfca8b97/05-knowledge/results/euclid_additive_ca_coherent_frobenius_charts_exact_inverse_periods_20261212.md) to an integral cyclotomic filtration: at precision s, the first s−1 most expensive potential leading choices can stay constant, and the lowest degree is carried by the remaining small factors. It is an endpoint-width result for the additive difference rule, not a count of coherent histories, a statement about nonlinear Rule 30, or an absolute shtuka.

## Standalone finite replay

Enumerate h-dimensional initial states and iterate the original inhomogeneous difference update, rather than testing the cyclotomic factors again.

```js
const assert=(ok,msg)=>{if(!ok)throw Error(msg);};
function cap(p,s,d,h){
 let a=1;while(d%p===0){a*=p;d/=p;}
 let r=s, b=p;while(a*(b-1)<h){r++;b*=p;}
 return p**r;
}
function returnTest(p,s,y,h){
 const Q=p**s,K=cap(p,s,y.length,h);let best=K,states=0;
 for(let z=0;z<Q**h;z++){
  const f=Array.from({length:h},(_,i)=>Math.floor(z/Q**i)%Q), a=f.slice();
  for(let k=1;k<=best;k++){
   for(const b of y){
    for(let i=0;i+1<h;i++)a[i]=(a[i]+a[i+1])%Q;
    a[h-1]=(a[h-1]+b)%Q;
   }
   if(a.every((v,i)=>v===f[i])){best=k;break;}
  }
  states++;
 }
 return {best,states};
}
let total=0,cases=0;
for(const [p,s,H,D] of [[2,1,5,6],[2,2,4,6],[2,3,3,6],[3,1,4,6],[3,2,3,6],[5,2,2,6]])
 for(let h=1;h<=H;h++)for(let d=1;d<=D;d++){
  const y=Array(d).fill(0);y[0]=1;
  const K=cap(p,s,d,h), b=returnTest(p,s,y,h);
  assert(b.best===K,"impulse");total+=b.states;cases++;
  if(d>=2){y[d-1]=p; y[Math.floor(d/2)]=(y[Math.floor(d/2)]+p)%(p**s);}
  else y[0]=(1+p)%(p**s);
  const c=returnTest(p,s,y,h);
  assert(c.best===K,"unit-sum");total+=c.states;cases++;
 }
const samples=[1,5,25].map(d=>[23,24,25].map(h=>cap(5,2,d,h)));
assert(JSON.stringify(samples)==="[[125,125,625],[125,125,125],[25,25,25]]","cutoff");
console.log({cases,total,samples});
```
