# Modular primitive ends plus log-phase occupancy: 122,393,717,515,462 outside sites

This combines the [logarithmic phase bound](https://github.com/eliottcassidy2000/math/blob/fd8d9703a24355dfe9361e8f06a39d325278a8b7/research/riemann-collatz-log-phase-rotation-reciprocal-budget.md)
with the [primitive-mod-3 reverse itinerary bound](https://github.com/eliottcassidy2000/math/blob/3759a0b75c37a540c56bd7988eb7120ce82ebb60/research/hardy-collatz-reverse-itinerary-primitive-mod-three-budget.md).
On Banthia's stated trajectory and ratio inputs it improves the
common quota to **122,393,717,515,462 odd sites at or above twice the
minimum**. In particular this check does not eliminate any candidate
period on its own.

For k odd sites, s above or at 2m, e exits from the first dyadic band,
and Δ=h log 2-k log 3, the two input inequalities are
```
k-s < er + 4(r+1)/3 + m/3^(r+1),
3mΔ < Ck-s/4-e/12,   C=0.72134754.
```
The first excludes multiples of 3 in the *source* of each itinerary
when counting candidate terminal marks. The second averages the
dyadic *phase* of each actual orbit site over shifted rational grids,
then charges e actual exit images at the higher reciprocal discount.
Neither substitutes independent distributions for the actual cycle.
If L is a certified positive lower bound for Δ, multiply by
A=3^(r+2)L and replace Δ by L. The difference between left and
right sides decreases with e once A r >= 1/12. Thus e=s is the
worst permitted choice, and the exact combined inequality is
```
A (k - 4(r+1)/3 - (r+1)s) < Ck - s/3 .
```
The replay uses exactly this expression, not independent upper
bounds for e in the two input inequalities.

For unlisted longer periods use the same [Rhin tail](https://github.com/eliottcassidy2000/math/blob/3759a0b75c37a540c56bd7988eb7120ce82ebb60/research/hardy-collatz-reverse-itinerary-primitive-mod-three-budget.md).
The constant 139 trillion from that proof already exceeds the new
quota. The first four numerical bounds below are
122393717515462, 134709820030376, 147219024769380, and 157372403941417.

```js
const S=10n**65n,J=1n<<64n;
function logs(q){let x=0n;for(let j=0n;j<70n;j++)x+=2n*S/((2n*j+1n)*q**(2n*j+1n));const d=141n*q**139n*(q*q-1n);return [x,x+70n+(2n*S+d-1n)/d]}
const [lo2,hi2]=logs(3n),[lo3,hi3]=logs(2n),D0=300000000n;
const q=53715833n,p=85137581n,W=190000000n;
if(q*lo3<=p*hi2 || (q*hi3-p*lo2)*W*3n*J+q*W*S>=3n*J*lo2)throw Error("phase approximation");
const num=72134754n,den=100000000n;
if(num*2n*lo2*W*2n*q<=den*(S*W*2n*q+2n*lo2*2n*q+2n*lo2*W))throw Error("mean constant");
const U=(k,s)=>216404262n*k-100000000n*s;

const rows=csv.trim().split(/\r?\n/).slice(1).map(a=>a.split(",").slice(0,3).map(BigInt));
let best=null;
for(const [N,k,h] of rows){
 const D=h*lo2-k*hi3;
 if(D<=0n)throw Error("log interval");
 let L=0n;
 for(let r=1n;r<90n;r++){
   const A=D0*D*3n**(r+2n);
   const den=3n*(A*(r+1n)-100000000n*S);
   const num=A*(3n*k-4n*(r+1n))-3n*216404262n*k*S;
   if(12n*r*A<D0*S||den<=0n||num<0n)continue;
   const x=num/den+1n;if(x>L)L=x;
 }
 if(best===null||L<best)best=L;
}
if(rows.length!==447||best!==122393717515462n)throw Error("replay");
```
