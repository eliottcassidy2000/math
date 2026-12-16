# The lower joined-collar threshold has positive second shift

Apply the [second-order critical-tilt operator](https://github.com/eliottcassidy2000/math/blob/e5637502c8ebd13da28b0cd252ca6e29cd4c5e8d/research/gilbreath-critical-tilt-second-order-mixed-curvature.md) at the [lower critical tilt](https://github.com/eliottcassidy2000/math/blob/6a68621c8d9c841fcd6da8974a82230b1703ab79/research/gilbreath-joined-collar-critical-tilt-integer-shifts.md). Write f_j for the j-th Taylor coefficient of the one-hole summed difference times the common analytic factor at θ. The first threshold is R=θλ+1+b, b=θ f₂/f₁. The second coefficient is
```
η = −[f₂ b² − b(f₂+3θ f₃) + 2θ f₃ + 3θ² f₄]/f₁.
```
Outward rational interval arithmetic certifies **0.082 < η < 0.086**. In particular the original 228-spacing collar has smaller failure probability at the first shifted tie on the finer scale: if λ(R−θλ−1−b) tends to a number below η, the difference is eventually negative; above η it is positive. No claim is made at second-order equality or about the upper tilt.

The code uses the previous exact bracket for θ. At that root the constant of the early-profile difference is exactly zero. The common factor is normalized to value one at θ, which does not affect a threshold. In its logarithmic Taylor coefficients, order one uses q/(1+q(θ−1))−q and order j≥2 uses its signed reciprocal-power expansion. Beyond N=10⁷, |q/(1+q(θ−1))|≤2/(p−18). For j≥2 the tail bound 2/(N−18) follows by bounding j^{-1}(2/(p−18))^j by 2/(p−18)². Order one has the same bound by the product of q and |q(θ−1)/(1+q(θ−1))|. Replace the tail by a symmetric interval; no prime asymptotic is used in the numerical certification. The lower failure intersection remainder is exponentially smaller than the term being compared, as in the cited first shift. This is a conditioned CRT result, not a claim about actual prime-run frequencies.

```js
const D=4, U=10n**36n,Z=[0n,0n];const lb=952786485532n*U/10n**12n,ub=952786485534n*U/10n**12n,theta=[lb,ub];
const fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),cl=(a,b)=>-fl(-a,b);
const mi=a=>a.reduce((x,y)=>x<y?x:y),ma=a=>a.reduce((x,y)=>x>y?x:y);
const ic=x=>[BigInt(x)*U,BigInt(x)*U], plus=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]];
const mt=(a,b)=>{const z=a.flatMap(x=>b.map(y=>x*y));return [fl(mi(z),U),cl(ma(z),U)];};
const dv=(a,b)=>{if(b[0]<=0n)throw Error("positive divisor");const z=a.flatMap(x=>b.map(y=>fl(x*U,y))),w=a.flatMap(x=>b.map(y=>cl(x*U,y)));return [mi(z),ma(w)];};
const cv=x=>[ic(x),Z,Z,Z,Z], X=[theta,ic(1),Z,Z,Z];
const add=(a,b)=>a.map((x,i)=>plus(x,b[i])),sc=(a,t)=>a.map(x=>mt(x,t));
const mul=(a,b)=>a.map((_,i)=>a.slice(0,i+1).reduce((s,x,j)=>plus(s,mt(x,b[i-j])),Z));
const inv=a=>{let b=[dv(ic(1),a[0])];for(let i=1;i<=D;i++)b.push(dv(neg(a.slice(1,i+1).reduce((s,x,j)=>plus(s,mt(x,b[i-j-1])),Z)),a[0]));return b;};
function geom(w){let E=[0,4];for(const a of w)E.push(E.at(-1)+6*+a);return [E,Array.from({length:35},(_,i)=>2*i+2).filter(x=>x%3!==2&&!E.includes(x))];}
function pair(w,v,d){const A=geom(w), B=geom(v);return [A[0].concat(B[0].map(x=>x+d)),A[1].concat(B[1].map(x=>x+d))];}
const N=10000000,S=new Uint8Array(N+1),P=[];for(let p=2;p<=N;p++)if(!S[p]){P.push(p);for(let j=p*p;j<=N;j+=p)S[j]=1}
function chart([E,H]){let Q=P.filter(p=>p>=5&&p<=149).map(p=>[p,new Set(E.map(x=>x%p))]);return H.reduce((s,h)=>add(s,Q.reduce((b,[p,R])=>R.has(h%p)?b:mul(b,add(cv(1),sc(add(X,cv(-1)),dv(ic(1),ic(p-R.size))))),cv(1))),cv(0));}
let L=cv(0);
for(const p of P)if(p>149){
 const q=dv(ic(1),ic(p-18)), h=plus(theta,ic(-1)),v=dv(q,plus(ic(1),mt(q,h)));let vj=ic(1);
 for(let j=1;j<=4;j++){vj=mt(vj,v);L[j]=plus(L[j],j===1?neg(dv(mt(mt(q,q),h),plus(ic(1),mt(q,h)))):dv(j%2?vj:neg(vj),ic(j)));}
}
for(let j=1;j<=4;j++){const e=cl(2n*U,BigInt(N-18));L[j]=plus(L[j],[-e,e]);}
let psi=[ic(1)];for(let n=1;n<=D;n++)psi.push(dv(L.slice(1,n+1).reduce((s,x,j)=>plus(s,mt(mt(ic(j+1),x),psi[n-j-1])),Z),ic(n)));
const A=chart(pair("1212221","1222121",228)),B=chart(pair("1222121","1212221",192));
const M=add(A,sc(B,ic(-1)));M[0]=Z;
const f=mul(mul(M,psi),inv(add(cv(1),sc(X,ic(-1)))));
const b=dv(mt(theta,f[2]),f[1]), eta=dv(neg(plus(plus(mt(f[2],mt(b,b)),neg(mt(b,plus(f[2],mt(ic(3),mt(theta,f[3])))))),plus(mt(ic(2),mt(theta,f[3])),mt(ic(3),mt(mt(theta,theta),f[4]))))),f[1]);
if(eta[0]<=82n*U/1000n||eta[1]>=86n*U/1000n)throw Error(eta.map(String));
console.log({b:b.map(x=>Number(x)/Number(U)),eta:eta.map(x=>Number(x)/Number(U))});
```
