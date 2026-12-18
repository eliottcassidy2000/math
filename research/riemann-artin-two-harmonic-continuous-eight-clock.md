# Certified two-harmonic cancellation at eight radians

For the named spectrum {0,δ,2δ}, a positive continuous correlated clock cancels all 18 off-diagonal characters at **δN=8**. This is strictly below the [seventh-root Fano grid](https://github.com/eliottcassidy2000/math/blob/5e60f6edec7f90f0043c5f5f9a1a701ba42f3e80/research/riemann-artin-two-harmonic-fano-clock.md) at 18π/7. It is an existence certificate, not a claim of optimality. Its positions need not lie on a rational common mesh. The exact Fano clock is still an alternative when a finite equally spaced mesh is required.

## Five real equations

In gap units put T=8. Use random permutations of (0,a,T−a), (b,c,T−b−c), and (T/3,T/3,T/3) with probabilities u,v,1−u−v. Let F(a,b,c,u,v) be the first and second marginal harmonic, split into real and imaginary parts, followed by the real first directed-difference harmonic. That last harmonic is real by the permutation symmetrization; on a single orbit its value is the average cosine over the three unordered pairs. As in the Fano construction, these five real vanishings kill every desired character, because a frequency triple either has a repeated value or is a permutation of 0,1,2.

Let P and A be the rational center and rational matrix below, and use the closed l-infinity ball of radius h=10^-7 about P. Every time and every weight is admissible throughout this ball. Every second partial of every component of F has absolute value at most 16 there: each phase is affine with coefficients bounded by two in each variable, the weights are nonnegative and sum to one, and a weight derivative changes at most two orbit terms. No differentiation in T is needed. Consequently ||DF(x)-DF(P)||_∞≤400h there.

The exact-arithmetic replay bounds ||F(P)||_∞<1.01e-11, ||A||_∞<100 and ||I−AB||_∞<.00101 where B is the forward difference of F at increment h. Each DF(P) entry differs from B by at most 8h. Hence ||I−A DF(x)||_∞<.00101+100(40h+400h)<.006 throughout the ball. Also ||A F(P)||_∞<1.01e-9. Thus x↦x−A F(x) is a contraction mapping the ball to itself. The center derivative estimate makes A invertible (the product A DF(P) differs from identity in norm by less than one), so the fixed point is a true zero of F. This certification avoids inferring exact vanishing from rounded clocks.

## Integer replay

The fixed point calculations below use scale 10^40. For sine and cosine at arguments of absolute value at most 16, the first omitted Taylor term bounds the alternating tail (less than 10^-70). Each recurrence truncation contributes at most 10^-40 locally; propagation over any subsequent number of steps has summed factor at most cosh(16), using the factorial denominators. The accumulated error is less than 10^-30, including representing T/3, multiplying by the weights and averaging. Errors in forward differences and in multiplying by A are therefore far smaller than the slack in the inequalities above.

```js
const S=10n**40n;
const D=(n,m=0n)=>BigInt(n)*S/10n**m;
const abs=x=>x<0n?-x:x;
const mul=(a,b)=>a*b/S;
const P=[3403875745520n,1140900143106n,1472207251873n,487719864527n,369422992616n].map(n=>D(n,12n));
const A=[[-305713,647302,244374,407546,-378581],[999862,-3077191,-1477464,-1356500,2052631],[-1202894,3185961,1439514,1390697,-2233038],[114882,-398096,-111924,-142093,184983],[-71323,375698,104800,152052,-209473]].map(row=>row.map(n=>D(n,5n)));
function sc(x,odd){
 if(abs(x)>16n*S)throw Error('angle');
 let j=odd?1:0,t=odd?x:S,v=t;
 for(;j+2<=160;j+=2){t=-(t*x*x)/(S*S*BigInt((j+1)*(j+2)));v+=t;}
 return v;
}
function F(p){
 const [a,b,c,u,v]=p, t=8n*S;
 const Z=[[0n,a,t-a],[b,c,t-b-c],[t/3n,t/3n,t/3n]];
 const weights=[u,v,S-u-v];
 const out=Array(5).fill(0n);
 for(let j=0;j<3;j++)for(let i=0;i<3;i++){
   const x=Z[j][i],d=x-Z[j][(i+1)%3];
   const w=[sc(x,0),sc(x,1),sc(2n*x,0),sc(2n*x,1),sc(d,0)];
   for(let k=0;k<5;k++)out[k]+=mul(weights[j],w[k])/3n;
 }
 return out;
}
const h=D(1,7n), z=F(P);
if(z.some(v=>abs(v)>=D(1,11n)))throw Error('residual');
const B=P.map((_,j)=>F(P.map((x,k)=>x+(j===k?h:0n))).map((x,i)=>(x-z[i])*S/h));
for(let i=0;i<5;i++){
 if(A[i].reduce((s,x)=>s+abs(x),0n)>=100n*S)throw Error('norm');
 let row=0n;
 for(let j=0;j<5;j++)row+=abs((i===j?S:0n)-A[i].reduce((s,x,k)=>s+mul(x,B[j][k]),0n));
 if(row>=D(1,3n))throw Error('inverse');
}
```

The 13 addresses move continuously in the same permutation-orbit template as the discrete Fano construction; the first orbit still lies on the boundary. The result is a finite readout theorem, not divisor location or arithmetic descent.
