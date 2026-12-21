# Translating the Collatz envelope drops the height intercept from 3 to 8/5

The exact Haar-tail exponent ρ for the joint affine envelope holds under the weaker height condition **n > λK + 8/5**. This improves the [intercept 3 argument](https://github.com/eliottcassidy2000/math/blob/cf3b2a02a8c1ebea6b65ef7618807b2ad57a7706/research/euler-collatz-exact-exponent-lower-height-intercept.md). The arithmetic envelope itself is still W=max((1+1/λ)A,A+B/b), with b=8/5. Its scalar fair-bit upper updates are W/2 and 3W/2+5/16, killed at W≤1.

Use **V(W)=(W−3/5)^q−29/200** on W>1, and zero on the killed state. Here q=log(log(2)/log(3/2))/log(3) and ρ=(2^{-q}+(3/2)^q)/2. This V is increasing and bounded away from zero on W>1. The coordinate translation makes the first-order change on the two branches have opposite signs, rather than paying the entire additive term with the constant shift.

For 1<W≤2 the even branch is killed. The difference ρ(W−3/5)^q−(3W/2+5/16−3/5)^q/2 is increasing: the odd translated argument exceeds (3/2)(W−3/5), and q−1<0. At W=1 it exceeds (ρ−1/2)29/200 by more than 0.000742. This proves the low-zone inequality.

For W>2, set x=1/(W−3/5), so 0<x<5/7. The excess of the two-branch average over the pure multiplicative q-moment is x^{-q}F(x), where
```
F(x) = ((1/2−3x/10)^q+(3/2+49x/80)^q−(1/2)^q−(3/2)^q)/2.
```
F is concave, F(0)=0. A tangent A+Bx at any point of this interval has A≥0. The function x^{-q}(A+Bx) has no strict interior maximum: the sign of its derivative is the sign of −qA+(1−q)Bx. Thus on each subinterval the tangent bound needs only its two endpoint tests (use the tangent at 0 on the first interval). Divide [0,5/7] into 32 equal parts and use midpoint tangents thereafter. The maximum certified upper bound is less than 0.004924, whereas the constant shift pays more than 0.004943. In both zones the surviving expectation is at most ρ V(W).

Consequently survival at depth t is at most
```
(((1+1/λ−3/5)^q−29/200)/((2/5)^q−29/200)) · ρ^t.
```
The cyclic-rotation lower bound already proved for noncontracting multiplier words is independent of b, so the exact exponent follows. This is a tail of the fair-bit envelope, not a proof of descent for a named integer.

## Exact rational interval certificate

All operations round outward at 32 decimal places. For the log series the atanh argument is at most .34 and truncating at degree 79 leaves remainder less than one unit. For exp the nonnegative input is at most 8 and the degree-90 remainder is also smaller than one unit, by summing a geometric majorant of the remaining terms. These bounds suffice for the numerical drift checks above without relying on floating-point logs.

```js

const P=10n**32n;
const exact=(n)=>[BigInt(n)*P,BigInt(n)*P];
const fl=(a,b)=>{if(b<=0n)throw Error('positive denominator');return a>=0n?a/b:-((-a+b-1n)/b)};
const lo=(a)=>a.reduce((u,v)=>u<v?u:v), hi=(a)=>a.reduce((u,v)=>u>v?u:v);
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
function mul(a,b){const c=a.flatMap(x=>b.map(y=>x*y));return [fl(lo(c),P),-fl(-hi(c),P)]}
function div(a,b){if(b[0]<=0n)throw Error('division interval');const c=a.flatMap(x=>b.map(y=>fl(P*x,y)));return [lo(c),hi(c)+1n]}
const r=(a,b)=>div(exact(a),exact(b)),one=exact(1),zero=exact(0);
function smallLog(z){const x=div(sub(z,one),add(z,one));if(x[0]<0n||x[1]>P*34n/100n)throw Error('log range');const xx=mul(x,x);let t=x,s=zero;for(let j=0;j<40;j++){s=add(s,div(t,exact(2*j+1)));t=mul(t,xx);}s=mul(exact(2),s);return [s[0],s[1]+1n];}
const LN2=smallLog(exact(2));
function logPt(x){if(x<=0n)throw Error('log positive');let z=[x,x],k=0;
 if(x<P){while(z[0]<P){z=mul(z,exact(2));--k}}
 else while(z[1]>2n*P){z=div(z,exact(2));++k}
 return add(smallLog(z),mul(exact(k),LN2));
}
function log([a,b]){return[logPt(a)[0],logPt(b)[1]]}
function expPt(z){if(z<0n)return div(one,expPt(-z));if(z>8n*P)throw Error('exp range');let t=one,s=t;
 for(let i=1;i<=90;i++){t=div(mul(t,[z,z]),exact(i));s=add(s,t);}return [s[0],s[1]+1n];}
function exp([a,b]){return [expPt(a)[0],expPt(b)[1]]}
const pow=(a,b)=>exp(mul(b,log(a))),q=div(log(div(LN2,log(r(3,2)))),log(exact(3)));
const u=r(1,2),v=r(3,2),d=r(3,5),c=r(5,16),a=r(29,200),p=r(3,10),s=r(49,80);
const pu=pow(u,q),pv=pow(v,q),rho=div(add(pu,pv),exact(2));
const x1=x=>sub(u,mul(p,x)),x2=x=>add(v,mul(s,x));
const F=x=>div(sub(add(pow(x1(x),q),pow(x2(x),q)),add(pu,pv)),exact(2));
const G=x=>mul(div(q,exact(2)),sub(mul(s,pow(x2(x),sub(q,one))),mul(p,pow(x1(x),sub(q,one)))));
let maxUpper=0n;
for(let i=0;i<32;i++){
 const l=r(5*i,224),h=r(5*(i+1),224),m=i?r(5*(2*i+1),448):zero;
 for(const b of [l,h])if(b[0]>0n){const upper=div(add(F(m),mul(G(m),sub(b,m))),pow(b,q))[1];if(upper>maxUpper)maxUpper=upper;}
}
const budget=mul(a,sub(one,rho));
const low=sub(sub(mul(rho,pow(sub(one,d),q)),div(pow(sub(add(v,c),d),q),exact(2))),mul(sub(rho,u),a));
if(maxUpper>=budget[0]||low[0]<=0n||sub(pow(sub(one,d),q),a)[0]<=0n)throw Error('drift failed');
for(const x of [maxUpper,budget[0],low[0]])console.log(x.toString());

```
