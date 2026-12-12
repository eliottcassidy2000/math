# A trace registry for marked Frobenius return charts

The four axis tests in [Euclid's reconstruction](https://github.com/eliottcassidy2000/math/blob/0e048c52318752f8e6a8f81fb98c8acf3812474f/05-knowledge/results/euclid_marked_frobenius_chart_reconstruction_from_axis_tests_20261212.md) recover the marked chart but not the arithmetic arrows between charts. Here is the extra registry for the finite-field transport model: the **untruncated** wild depth and the tame degree modulo the characteristic, in addition to the sector label. This recovers both arrows, their ranks even when the charts plateau, and their duals. It is a finite-field model and not an absolute-shtuka construction.

Fix a characteristic p, a base F_q, and F the q-Frobenius. Write d=d_0 L for the coefficient field degree, L a power of p, and use a splitting field K for the finitely many tame eigenvalues being studied. In the sector lambda with lambda^d=1 use t=F/lambda-1. Hold all spatial marked equations and cutoffs fixed when comparing d|e=d'_0 M. In the normalized binomial presentation write B_L for the chart:
```
B_L = K[t,Y_1,...,Y_r]/(t^L,Y_i^{P_i}-t^{s_i},Y_i^{k_i}).
```
The same calculation works before normalization if all equations are compatible under coefficient projection. An infinite s_i denotes a zero wrap.

**Exact formulas in trace-compatible coordinates.** On an old sector, set delta=M-L and c=d'_0/d_0 in F_p^*. Then inclusion I and field trace T, descended to the spatial quotient, are
```
I(x) = c*t^delta*x;      T(y) = y mod t^L.
```
Trace is zero on newly born sectors. In residue slot w_i between 0 and P_i-1, put h(w)=min_i s_i max(0,ceil((k_i-w_i)/P_i)), with 0*infinity interpreted as zero. The slot lengths are a=min(L,h(w)), b=min(M,h(w)). The trace rank on this slot is a and the inclusion rank is max(0,b-delta). In particular, even if both marked charts are exactly the same nonzero ring, inclusion can be zero and trace an isomorphism. For example in characteristic 2 use L=2,M=4 and the one-axis equation Y^2=t with cutoff Y^3=0. The ring on each side is K[Y]/Y^3, t=Y², but I is zero on both residue slots.

**Proof of the arithmetic normalization.** A normal generator at degree e traces to a normal generator at degree d: the conjugate traces are disjoint orbit sums of a basis. One can choose generators coherently throughout all degrees. Relative to any generator upstairs, prescribing a downstairs normal generator prescribes a unit in the quotient F_q[C_d] of F_q[C_e]. Units lift through this surjection (decompose the commutative finite Artinian source into local factors, lifting a unit in all factors that survive and taking 1 in factors killed by the quotient). For a finite diagram choose a common multiple of all degrees, then trace down. The resulting finite nonempty choice sets have a compatible global element by compactness. In these coordinates field trace literally projects group rings. Inclusion is transfer, multiplication by the geometric sum of F^{jd}, 0≤j<e/d, on a lift. In an old sector F^{d}=(1+t)^d and this sum is the polynomial quotient ((1+t)^e-1)/((1+t)^d-1). Its numerator starts d'_0 t^M and its denominator d_0 t^L, with all subsequent terms in the numerator and denominator at least M and L degrees higher, respectively. Thus modulo t^M the quotient is exactly c*t^delta. In a born sector the denominator is invertible and the numerator vanishes. Inclusion is a module map rather than a unital ring map. Both maps respect each fixed spatial ideal; trace commutes with all marked operators and transfer kills the ambiguity in lifting a coefficient by t^L. The rank now follows from the monomial slot heights.

**Duality keeps the discarded slots on the opposite side.** Let S_L be the uncut algebra (omit Y_i^{k_i}). The functional extracting the coefficient of t^{L-1} product(Y_i^{P_i-1}) gives an exact perfect pairing by multiplication: on the residue monomial basis its matrix is anti-diagonal, since a wrapped coordinate cannot end in residue P_i-1. For the cutoff ideal J the dual of S_L/J is exactly Ann(J) in S_L, not another copy of the same quotient by default. In the slot paired to w (its spatial complement), it consists of coefficient powers from L-a to L-1. The adjoint of T is multiplication by t^delta on these annihilators; the adjoint of I is c times projection. In particular the zero-inclusion plateau is not a duality failure: it pairs with zero projection on the appropriate annihilator, rather than with the nonzero original trace.

The hidden tame unit genuinely matters: in characteristic 5, the lambda=1 charts at 1|2 and 1|3 with t=0 and the same spatial chart have identical axis tests; their normalized transfers are multiplication by 2 and 3. The hidden wild depth matters independently by the plateau example. Labels matter because they identify sectors born on an extension. The registry is absolute across any chain: delta adds, c multiplies, and projection composes. This is the precise extra data the nested marked rings do not report. It supplies finite transport and duality, not an intersection pairing or positivity over Spec Z.

## Replay

The geometric sum is generated by literal repeated multiplication by 1+t rather than its closed form. 3,391 basis inclusion checks and 42,346 basis duality checks.

```js
function replay(){
let seed=192083, rand=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n;};
let maps=0,duals=0;
const add=(v,a,b,p)=>v.map((x,i)=>(x+a*b[i])%p);
for(const p of [2,3,5,7])for(let trial=0;trial<150;trial++){
 const L=p**rand(2), M=L*p**rand(3), f=1+rand(8), g=1+rand(8);
 if(f%p===0||g%p===0)continue;
 const d=f*L,e=d*g*M/L,delta=M-L;
 let U=Array(M).fill(0);U[0]=1;
 let t=U.slice(),z=U.map(()=>0);
 for(let k=0;k<e;k++){
  if(k%d===0)z=add(z,1,t,p);
  for(let a=M-1;a>0;a--)t[a]=(t[a]+t[a-1])%p;
 }
 if(z.some((x,i)=>x!==(i===delta?g%p:0)))throw Error("trace element");
 const r=1+rand(3), N=Array.from({length:r},()=>1+rand(4)), 
 s=N.map(()=>1+rand(12)), k=N.map(n=>1+rand(3*n));
 function l(B,w){return Math.min(B,...w.map((x,i)=>s[i]*Math.max(0,Math.ceil((k[i]-x)/N[i]))));}
 for(let w=0;w<N.reduce((a,b)=>a*b,1);w++){
  let b=w;const W=N.map(n=>{const c=b%n;b=Math.floor(b/n);return c;});
  const b0=l(L,W),b1=l(M,W);
  for(let a=0;a<b0;a++){
   const y=z.map((_,i)=>a<=i&&i<b1?z[i-a]:0);
   if(y.some((x,i)=>x!==(i===a+delta&&i<b1?g%p:0)))throw Error("include");
   for(let j=M-b1;j<M;j++){
    const lhs=y[M-1-j];
    const rhs=a+j===L-1&&j<L?g%p:0;
    if(lhs!==rhs)throw Error("dual include");duals++;
   }
   maps++;
  }
  for(let a=0;a<b1;a++)for(let j=L-b0;j<L;j++){
   if((a+j===L-1&&a<b0)!==(a+j+delta===M-1))throw Error("dual trace");duals++;
  }
 }
}
return {maps,duals};}
console.log(replay());
```
