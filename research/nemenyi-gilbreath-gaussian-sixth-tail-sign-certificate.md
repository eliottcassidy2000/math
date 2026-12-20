# The Gaussian sixth-order signed-tail coefficient has one sign

For every real p>0, the coefficient of k^(−p−6) in the **signed** Gaussian tangent-total curvature tail is strictly negative. This refers to the actual coefficient with its common negative prefactor, not the stripped coefficient.

Use [the sixth-order formula](https://github.com/eliottcassidy2000/math/blob/f421889f84abd607ab9d0d9bc8f7fa5ba6cebba8/research/weil-gilbreath-tangent-tail-all-even-orders.md). Multiply its stripped coefficient by p+6. The answer is a polynomial of degree at most four, with coefficients in ascending order enclosed by the following rational decimal intervals (rounded outward):

| Degree | Lower | Upper |
|---:|---:|---:|
| 0 | 0.02001926 | 0.02001930 |
| 1 | 0.01343202 | 0.01343223 |
| 2 | 0.00506586 | 0.00506612 |
| 3 | 0.00088284 | 0.00088295 |
| 4 | 0.00006406 | 0.00006408 |

All are positive, so no root isolation in the weight exponent is necessary. Dividing by p+6 preserves this strict sign; the prefactor −α s^(−p−1)p(p+1) reverses it.

## Certificate

Use [the Gaussian lane](https://github.com/eliottcassidy2000/math/blob/ac68ef157f969a662cbdb0d3f3e2c2f77f0236a6/research/gilbreath-heterogeneous-deficit-full-envelope.md), with u=√(1−(1−z)²) and Δ(z)=log((1−u²)/(1+u²))+u log((1+u)/(1−u)). Its tangent point satisfies sΔ′(s)=Δ(s), uniquely as shown there. The replay brackets it between 0.78876786502820 and 0.78876786502830, and computes the degree-six Taylor series of Δ(s(1+x)) over this entire interval. Ratios of coefficients at orders j and 2 are the required normalized tangent coefficients g_j for j≥2. For the integral part, expand (u−1/2)^i under the polynomial integral over [0,1/2]; the switch-strip coefficients are the exact ones from the sixth-order formula. Interpolating the degree-four polynomial from p=0,…,4 by Newton differences uses only rational arithmetic. Arithmetic below encloses every quantity in scaled integer intervals, including the square root and the logarithm; the log remainder is bounded by the tail of the series for 2 artanh((x−1)/(x+1)).

```js
function certificate() {
const Q=10n**34n;
function down(n,d){if(d<0n)return down(-n,-d); let k=n/d; return n<0n&&n%d!==0n?k-1n:k;}
const up=(n,d)=>-down(-n,d);
const I=(n,d=1)=>[down(BigInt(n)*Q,BigInt(d)),up(BigInt(n)*Q,BigInt(d))];
const lo=a=>a.reduce((x,y)=>x<y?x:y), hi=a=>a.reduce((x,y)=>x>y?x:y);
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
const prod=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return [down(lo(p),Q),up(hi(p),Q)];};
const div=(a,b)=>{if(b[0]<=0n&&b[1]>=0n)throw 'interval division'; let p=a.flatMap(x=>b.map(y=>down(x*Q,y))),r=a.flatMap(x=>b.map(y=>up(x*Q,y)));return [lo(p),hi(r)];};
const sqr=a=>prod(a,a);
function isqrt(n){if(n<0n)throw 'sqrt';if(n<2n)return n;let x=n,y=(x+1n)/2n;while(y<x){x=y;y=(x+n/x)/2n;}return x;}
const sqrt=a=>[isqrt(a[0]*Q),isqrt(a[1]*Q)+1n];
function ln(x){const r=div(sub(x,I(1)),add(x,I(1))),r2=sqr(r);let pow=r,v=I(0);
for(let j=0;j<1000;j++){v=add(v,div(pow,I(2*j+1)));pow=prod(pow,r2);}
const abs=[0n,hi([pow[1],-pow[0]])],rem=div(abs,prod(I(2001),sub(I(1),r2)))[1];
return prod(I(2),[v[0]-rem,v[1]+rem]);}
const z=x=>[x,...Array.from({length:6},()=>I(0))];
const A=(a,b)=>a.map((v,j)=>add(v,b[j])),M=(a,b)=>a.map((_,j)=>a.slice(0,j+1).reduce((r,x,i)=>add(r,prod(x,b[j-i])),I(0))),C=(a,c)=>a.map(x=>prod(x,c));
function P(a){let o=z(div(I(1),a[0]));for(let i=1;i<=6;i++){let s=I(0);for(let j=1;j<=i;j++)s=add(s,prod(a[j],o[i-j]));o[i]=neg(div(s,a[0]));}return o;}
function L(a){let d=a.map((_,i)=>i<6?prod(I(i+1),a[i+1]):I(0)),u=M(d,P(a));return [ln(a[0]),...u.slice(0,6).map((x,i)=>div(x,I(i+1)))];}
function S(a){let v=z(I(1)),o=z(I(1)),f=C(a,div(I(1),a[0])),c=I(1);f[0]=I(0);for(let j=1;j<=6;j++){v=M(v,f);c=prod(c,I(3-2*j,2*j));o=A(o,C(v,c));}return C(o,sqrt(a[0]));}
function D(s){let z0=z(sub(I(1),s));z0[1]=neg(s);let v=M(z0,z0),u=S(A(z(I(1)),C(v,I(-1))));
return A(L(M(v,P(A(z(I(2)),C(v,I(-1)))))),M(u,A(L(A(z(I(1)),u)),C(L(A(z(I(1)),C(u,I(-1)))),I(-1)))));}
const l=I(78876786502820n,10n**14n),h=I(78876786502830n,10n**14n);
if(sub(D(l)[1],D(l)[0])[0]<=0n||sub(D(h)[1],D(h)[0])[1]>=0n)throw 'root bracket';
const ds=D([l[0],h[1]]),g=[I(0),I(0),I(1),...ds.slice(3).map(x=>div(x,ds[2]))];
const B=(n,k)=>{let v=1;for(let j=1;j<=k;j++)v=v*(n-j+1)/j;return v;};
const iM=(j,i)=>{let a=I(0);for(let l=0;l<=i;l++)a=add(a,I(B(i,l)*(-1)**(i-l),(j+l+1)*2**(i+j+1)));return a;};
const [,,,e,f,k]=g,T=prod(I(-1,8),add(I(1),e));
function F(q,m){let a=I(0),v=I(1);
for(let i=0;i<=m;i++){for(let j=2;j<=m-i+2;j++){let t=m-i-j+2;a=add(a,prod(prod(prod(v,g[j]),I(2*B(j+t-2,t),2**t)),iM(j,i)));}v=prod(v,I(-q-i,i+1));}
if(m===2)return sub(a,sqr(T));
const d21=add(I(1,2),sub(prod(I(3,2),e),I(q))),d12=add(add(I(1,4),prod(I(3,4),e)),sub(prod(I(1,2),f),prod(I(q,8),add(I(1),e)))),d03=prod(I(1,32),add(add(I(1),prod(I(3),add(e,f))),k));
return add(add(a,prod(I(2,3),prod(d21,prod(T,sqr(T))))),add(prod(d12,sqr(T)),prod(I(2),prod(d03,T))));}
function V(p){return add(sub(F(p+2,4),prod(I((p+6)*(p+5),24),F(p+2,2))),I(7*(p+6)*(p+3)*(p+4)*(p+5),69120));}
let d=[0,1,2,3,4].map(V),o=z(I(0)),q=z(I(1));for(let i=0;i<5;i++){o=A(o,C(q,d[0]));d=d.slice(1).map((v,j)=>sub(v,d[j]));let u=z(I(-i));u[1]=I(1);q=C(M(q,u),I(1,i+1));}
if(o.slice(0,5).some(c=>c[0]<=0n))throw 'coefficient positivity';
return {s:[l[0],h[1]].map(x=>Number(x)/Number(Q)),coeff:o.slice(0,5).map(c=>c.map(x=>Number(x)/Number(Q)))};
}
console.log(certificate());
```

This is a model coefficient sign, not a statement about consecutive primes.
