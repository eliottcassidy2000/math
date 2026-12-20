# The even-minus-odd energy increases at every primorial step

[Euler found the first positive wheel at 30](https://github.com/eliottcassidy2000/math/blob/4ad7205be80c6593c46c07c908d21bbc3c91971a/research/euler-gilbreath-wheel-first-even-order-sign-flip.md). There is no later sign flip: the unnormalized even-minus-odd interaction energy is **strictly increasing along the primorials starting at 2**. The convergence to the previously certified [positive residual](https://github.com/eliottcassidy2000/math/blob/8d9088fae1a8d5cb5978cd39fe9e3dac49f6895b/research/gilbreath-wheel-even-order-residual-certified-positive.md) is from below, with an explicit two-term tail.

## The same odd-divisor functional at each insertion

Write R=2W and let L_W act on a function of d by summing over divisors of W with signed local weights 1+α_r if r is absent and −α_r if present, where α_r=(r−1)^(-2). These weights sum to one at each slot. Put f(d)=2E(d)−E(2d), where E is the grid discrepancy. The interaction parity residual at R is L_W f. A new odd prime p changes it by

    α_p L_W[f(d)−f(pd)].

Let Q(d)=2Remainder(d)−Remainder(2d), using the positive exact remainder of the log-grid formula, and put A_W=Σ_(r|W) α_r log r and P_W=∏_(r|W)(1+α_r). The increment divided by α_p becomes

    log² p − 2(1+log 2+A_W)log p + L_W[Q(d)−Q(pd)].

The first part is a quadratic in log p, bounded below by −(1+log 2+A_W)². For the other part, Q is positive and decreasing: apply 2−the scaling-by-2 contribution to the positive Laplace mixture, obtaining the nonnegative decreasing kernel 2 exp(−dt)−exp(−2dt). Also Q(d)≤π²/d. Retaining the d=1 term and bounding all other signs by their absolute weights gives

    L_W[Q(d)−Q(pd)] ≥ P_W[Q(1)−π²/p−loss],
    loss=π² [∏_(r odd prime)(1+1/(r((r−1)²+1)))−1].

The checks below give A_W≤0.534, Q(1)>4.90, loss<0.86. For p≥23 in the primorial sequence P_W>1.39, so the increment numerator is at least

    1.39·(4.90−9.87/23−0.86)−2.228² > 0.055.

For p=3,5,7,11,13,17,19 the same exact increment can be enclosed directly by rational Stieltjes intervals over the finitely many odd divisors. Its certified lower endpoints are, respectively, 0.08105, 0.02121, 0.01179, 0.00780, 0.00652, 0.00517, 0.00461 (rounded down). This proves strict monotonicity without extrapolating the pattern of the first wheels.

## How far below the limit?

Let A_∞=Σ_(r odd prime) log r/(r−1)² and c_∞=1+log 2+A_∞. The increment formula and bounded total signed weights give

    B(−1) − (even-minus-odd energy at the primorial through y)
      = [log y + 1 − 2c_∞]/y + O(1/(y log y)).

Indeed each remaining increment is [log²p−2c_∞ log p+O(1)]/(p−1)²; replacing A_W by A_∞ costs only O(1) in each numerator since the omitted sum is O(log p/p) even over integers. Partial summation with the [classical PNT error](https://www.persee.fr/doc/marb_0770-8459_1899_num_59_1_2449) gives tails (log y+1)/y for log²p/p², 1/y for log p/p², and O(1/(y log y)) for 1/p². The signed prime-2 slot changes the limiting **interaction energy**, not the ordering or abundance of consecutive prime gaps.

## Directed interval replay

The replay includes the bounds for A_W, P_W, Q(1), and loss. The tail of A is bounded by an integral over all integers beyond 200,000. For the loss product beyond 200 use Σ_(n>200)1/[n(n−1)²] and a rational exponential upper bound. The Stieltjes estimates and the convergent marked series avoid evaluating a divergent inverse-grid series in any finite check.

```js
console.log((()=>{const D=10n**24n;function f(a,b){if(b<=0n)throw Error("denom");return a>=0n?a/b:-((-a+b-1n)/b)};function rat(a,b=1){a=BigInt(a)*D;b=BigInt(b);return [f(a,b),-f(-a,b)];}
const a=(x,y)=>[x[0]+y[0],x[1]+y[1]],neg=x=>[-x[1],-x[0]],s=(x,y)=>a(x,neg(y)),m=(x,y)=>{let A=[x[0]*y[0],x[0]*y[1],x[1]*y[0],x[1]*y[1]].sort((a,b)=>a<b?-1:a>b?1:0);return [f(A[0],D),-f(-A[3],D)];},q=(x,y)=>{if(y[0]<=0n)throw Error("den");return m(x,[f(D*D,y[1]),-f(-D*D,y[0])]);};const one=rat(1),zero=rat(0),two=rat(2);
function logUnit(n,d){const v=rat(n-d,n+d),w=m(v,v);let t=v,z=zero;for(let k=0;k<28;k++){z=a(z,q(t,rat(2*k+1)));t=m(t,w);}z=m(two,z);return [z[0],z[1]+1n];}
const L=logUnit(2,1);
function log(n){let d=1,k=0;while(2*d<=n){d*=2;k++;}return a(m(rat(k),L),logUnit(n,d));}
let Z={};for(let k=2;k<=25;k++){let u=zero;for(let n=1;n<=1000;n++)u=a(u,rat(1,BigInt(n)**BigInt(k)));Z[k]=[a(u,rat(1,BigInt(k-1)*1001n**BigInt(k-1)))[0],a(u,rat(1,BigInt(k-1)*1000n**BigInt(k-1)))[1]];}
const mo=q(Z[3],rat(6)),mi=q(Z[5],rat(60)),mj=q(Z[7],rat(126)),K=s(Z[2],one);
function intR(d){let dig=d===1?one:zero;if(d>1){let power=BigInt(d);for(let k=1;k<=24;k++){let term=q(Z[k+1],rat(power));dig=k%2?a(dig,term):s(dig,term);power*=BigInt(d);}
 // next term is bounded by zeta(2)/d^25
 dig=[dig[0],a(dig,q(Z[2],rat(power)))[1]];}
 const u=rat(d*d),g=a(q(Z[2],rat(d)),m(two,dig));
 const tl=q(mo,a(u,q(mi,mo))),tu=s(q(mo,u),q(m(mi,mi),m(u,a(m(u,mi),mj))));
 return [s(g,tu)[0],s(g,tl)[1]];}

const Y=200000,C=new Uint8Array(Y+1),P=[];for(let p=2;p<=Y;p++)if(!C[p]){P.push(p);for(let j=p*p;j<=Y;j+=p)C[j]=1;}
let A=zero,W=one;for(const p of P)if(p>2){A=a(A,m(rat(1,(p-1)**2),log(p)));if(p<=200)W=m(W,a(one,rat(1,p*((p-1)**2+1))));}
A[1]+=rat(7,100000)[1];W[1]=m(W,a(one,rat(1,199**2)))[1];
const loss=m(m(rat(6),Z[2]),s(W,one)), Q=d=>s(m(two,intR(d)),intR(2*d)), Q1=Q(1);
if(A[1]>rat(534,1000)[0]||loss[1]>rat(86,100)[0]||Q1[0]<rat(49,10)[1])throw Error("uniform bound");
let A0=zero,P0=one,old=[{d:1,w:one}], rows=[];
for(const p of [3,5,7,11,13,17,19]){let z=log(p),numerator=m(z,s(z,m(two,a(a(one,L),A0)))),R=zero;
 for(const {d,w} of old)R=a(R,m(w,s(Q(d),Q(p*d))));
 numerator=a(numerator,m(P0,R));const inc=q(numerator,rat((p-1)**2));
 if(inc[0]<=0n)throw Error([p,...inc.map(String)].join());
 rows.push([p,...inc.map(x=>Number(x)/Number(D))]);A0=a(A0,m(rat(1,(p-1)**2),z));P0=m(P0,a(one,rat(1,(p-1)**2+1-1)));
 old=old.concat(old.map(({d,w})=>({d:p*d,w:m(w,rat(-1,(p-1)**2+1))})));
}
if(P0[0]<rat(139,100)[1])throw Error("product");
const uniform=s(m(rat(139,100),s(s(rat(49,10),rat(987,2300)),rat(86,100))),m(rat(2228,1000),rat(2228,1000)));
if(uniform[0]<=0n)throw Error("uniform floor");
return {A:A.map(x=>Number(x)/Number(D)),loss:loss.map(x=>Number(x)/Number(D)),Q1:Q1.map(x=>Number(x)/Number(D)),rows,uniform:uniform.map(x=>Number(x)/Number(D))};})());
```
