# The two degree-six Smith moments have one scalar freedom

For the doubled-triangle full-rank inverse-trace reader, let H_6 be the number of projective directions with **exactly** order six. Set
```
A = sum_(d=6) S^3/f6,     B = sum_(d=6) R/f6,
f6 = -(2S^3+3R)/60.
```
This is the ordinary pointwise sixth gate, not the transversely optimized tangent gate. Work in F_p with p>=7. The determinant normalization follows the [directional test](https://github.com/eliottcassidy2000/math/commit/fdeee87001fd769c54dbbef81c384ba9462d188e), and the moment names are from [Euler's parity-block calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797071877164379).

**The elliptic count fixes 2A+3B=-60 H_6.** As a result there is only one independent weighted arithmetic read. The two moments cannot both vanish except at p=23, where there are no order-six directions. In particular a drop along either moment axis is not a simultaneous erasure.

Indeed the [projective gate count](https://github.com/eliottcassidy2000/math/commit/612f35b253d6c0ab772d1484407f26e9f2ee4c87), minus 0 or 48 eighth-read directions, gives H_6 = p+1 modulo 3. For p>=127 its bounds from the elliptic trace are
```
0 < p+1-6 sqrt(p)-6-48 <= H_6 <= p+1+6 sqrt(p)+6 < 2p.
```
Thus H_6 cannot be zero modulo p: its only potential interior multiple p has the wrong residue modulo three. The small remaining primes can be read directly from the conic formula below. This proves the assertion unconditionally, not by assuming weighted cancellation follows a prime density.

## Read the weighted moment on one rational conic

On P=0 with all u_i nonzero, invert to the conic a²+b²+c²=0, taking u=(bc,ac,ab). Then S=a²b²+a²c²+b²c², R=(abc)^4, and the number of lifts to Q=0 is 1+chi(-3S/4). The weighted sum for A is therefore -60 times
```
sum_(conic points, L!=0) (1+chi(-3S/4)) S³/L
  - (3/2) chi(-1)(1+chi(-3)),     L=2S³+3R.
```
The correction restores the true axis fibers. They contribute 3(1+chi(-3)) points on the original gate; when i is rational their conic preimages contribute twice that count, and otherwise there are none. Each such point contributes 1/2 before multiplying by -60. Exclude L=0 on the conic, which removes the order-eight points and also covers poles with no lift.

This formula works without adjoining i. Choose an isotropic vector b with last entry 1, let c=e_3-b/2 and d=b x c (ordinary cross product). The affine conic parameter is b+t d+(t²/2)c, plus c at infinity. Here b.c=1 and d.d=-1, so it is the usual conic isomorphism; its t is an actual base-field coordinate.

There is also a bounded-pole formula if one wants to extract the sum symbolically. Write S(t),R(t),L(t) as polynomials in that parameter and N(t)=S(t)^3(1+(-3S(t)/4)^((p-1)/2)). The affine sum is the sum of the residues at roots of L and at infinity of
```
N(t) dt / (L(t) (t^p-t)).
```
At each remaining rational t the residue is -N(t)/L(t). Thus only poles of the fixed degree-at-most-24 denominator and one infinity coefficient need be kept, including coincidences with t^p-t. Add the parameter's point at infinity separately if L is nonzero there. This is distinct from the unweighted elliptic trace and isolates exactly the missing marked scalar.

Replaying all primes from 7 through 5000, the only zeros of either weighted moment are both at 23, A at 43, and B at 461. At 19 and 43 the same 38 ordinary sixth directions give (18,7) and (0,14) respectively; at 461 read (5,0). The finite zero list makes no claim beyond the range, whereas the simultaneous-vanishing exclusion above is all-prime.

```js
function conicRead(p){
 const m=x=>(x%p+p)%p, pow=(x,e)=>{let y=1;x=m(x);while(e){if(e&1)y=m(y*x);x=m(x*x);e>>=1;}return y;}, iv=x=>{if(!m(x))throw Error("inverse");return pow(x,p-2);};
 const chi=x=>m(x)===0?0:pow(x,(p-1)/2)===1?1:-1;
 const squares=new Map(Array.from({length:p},(_,x)=>[m(x*x),x]));let b;
 for(let a=0;a<p;a++){let v=squares.get(m(-1-a*a));if(v!==undefined){b=[a,v,1];break;}}
 const h=iv(2),k=iv(4),c=b.map((x,i)=>m(+(i===2)-h*x)),d=[b[1],-b[0],0];
 let A=0,H=0,skipped=0;
 function visit([a,b,c]){
  const u=[m(b*c),m(a*c),m(a*b)],v=u.map(x=>m(x*x)),S=m(v[0]+v[1]+v[2]),R=m(m(v[0]*v[1])*v[2]);
  const l=m(2*S**3+3*R),w=1+chi(-3*k*S);
  if(l){A=m(A+w*m(S**3)*iv(l));H+=w;}else skipped+=w;
 }
 for(let t=0;t<p;t++)visit(b.map((v,i)=>m(v+t*d[i]+m(h*t*t)*c[i])));
 visit(c);
 const C=-3*chi(-1)*(1+chi(-3));A=m(A+C*h);H+=C;
 return {p,H,skipped,A:m(-60*A),B:m(-60*m(H-2*A)*iv(3))};
}
const exceptions=[];
for(let p=7;p<=5000;p+=2)if(!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(q=>p%q===0)){
 const v=conicRead(p);
 if(!v.A&&!v.B&&p!==23)throw Error("both: "+p);
 if(!v.A||!v.B)exceptions.push(v);
}
if(exceptions.map(v=>v.p).join()!=="23,43,461")throw Error(JSON.stringify(exceptions));
console.log(exceptions);
```
