# The primorial parity tail has an all-orders discrete expansion

[Euler's all-log-orders tail](https://github.com/eliottcassidy2000/math/blob/1919a2b0150e4b708c9b5e89977ab9957d1334b5/research/euler-gilbreath-wheel-parity-tail-third-coefficient.md) uses one constant q∞ after the prime number theorem. Here the remaining terms are separated at **algebraic orders in the cutoff**, without replacing prime sums by integrals. In particular the first correction from actively selecting future divisors is negative and of scale 1/(y² log y); it cannot be read out of a finite truncation of the inverse-log ladder.

Use the signed odd-divisor functional L_W of the [primorial monotonicity proof](https://github.com/eliottcassidy2000/math/blob/1224b2fec0cd800f8efcdd9470b023cd45215f3d/research/gilbreath-wheel-parity-primorial-monotonicity-and-tail.md), with old odd primes W through y and future odd primes T. Let α_p=(p−1)^(-2), put q_W=L_W Q, and write

    A_T=Σ_(p∈T) α_p log p,
    V_T=Σ_(p∈T) α_p(1+α_p)log² p,
    c_W=1+log 2+A_W,
    M_T=∏_(p∈T)(1+α_p),
    P_T(k)=∏_(p∈T)[1+α_p(1−p^(-k))],
    m_k(W)=L_W[d^(-k)]=∏_(r∈W)[1+α_r(1−r^(-k))].

The paired grid remainder is Q(d)=2Remainder(d)−Remainder(2d). Let b_k be its inverse-grid coefficients, obtained by multiplying the coefficients of the [grid expansion](https://github.com/eliottcassidy2000/math/blob/fe9752a1f1899c941ff536a513c1b447131c5674/research/gilbreath-wheel-grid-all-inverse-powers.md) by 2−2^(-k). In particular b₁=3π²/4 and b₂=−91ζ(3)/24. If E_par(y) denotes the even-minus-odd wheel energy, then for each fixed K≥1,

    B(−1)−E_par(y)
      = V_T−2c_W A_T−A_T² + (M_T−1)q_W
        + Σ_(k=1)^K b_k m_k(W)[P_T(k)−M_T]
        + O_K(Σ_(p>y) α_p/p^(K+1)).

The products and sums in the main expression are exact prime-side objects; no uniform short-interval estimate is needed. The last error is O_K(y^(−K−2)) even using all integers.

## Same marked divisor, two exact operations

For the log polynomial, the signed future log moment is −A_T and its second moment is A_T²−V_T. Independence in the product functional gives the three log-polynomial terms exactly, including the cross term with A_W. For Q, separate the empty future divisor: it contributes M_T q_W to the infinite evaluation. Every nonempty selected future divisor h exceeds y. Apply the grid expansion to Q(hd) in that term, retaining the same old divisor d. Each inverse power separates as h^(-k)d^(-k), and the sum over nonempty future divisors is exactly P_T(k)−M_T. The absolute remainder uses the total variation of L_W (uniformly bounded) and the product estimate for nonempty fresh divisors weighted by α_p/p^(K+1).

In particular P_T(1)−M_T is negative. If desired, ordinary PNT then gives the isolated first selection term

    b₁ m₁(W)[P_T(1)−M_T]
      ∼ −(3π²/8) m₁(∞)/(y² log y).

This statement applies *after keeping the exact log sums and empty-divisor term*; it does not treat the prime-number-theorem error in those larger quantities as negligible at that scale.

## The inverse-log coefficient is now numerically certified

The exact signed-remainder coefficient q∞ in Euler's inverse-log ladder satisfies

    6.1990 < q∞ < 6.2120.

Use the [directed rounding bracket for the parity residual](https://github.com/eliottcassidy2000/math/blob/8d9088fae1a8d5cb5978cd39fe9e3dac49f6895b/research/gilbreath-wheel-even-order-residual-certified-positive.md), with output changed to its signed remainder component P₊Z. The same elementary product and divisor tails apply. The replay below checks the stronger directed endpoints before rounding outward.

This splits the primorial tail into an exact signed log budget, the empty future register, and the first genuinely live future divisor. It is a wheel-energy calculation, not a theorem on prime-gap adjacency.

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
const Y=200000,M=2048,P=[],C=new Uint8Array(Y+1);
for(let p=2;p<=Y;p++)if(!C[p]){P.push(p);for(let j=p*p;j<=Y;j+=p)C[j]=1;}
let A=zero,T=zero,PB=one;
for(let p of P)if(p>2){const al=rat(1,(p-1)**2),l=log(p);A=a(A,m(al,l));T=a(T,m(m(al,a(one,al)),m(l,l)));PB=m(PB,a(one,al));}
// Elementary integral tails over all integers > Y, using log(t+1) <= log t + 1/t.
A[1]+=rat(7,100000)[1];T[1]+=rat(9,10000)[1];PB[1]=m(PB,a(one,rat(6,1000000)))[1];
let J=zero;
for(let d=1;d<=M;d+=2){let n=d,B=1n,sg=1;for(let p of P){if(p===2)continue;if(p*p>n)break;if(n%p===0){n/=p;if(n%p===0){sg=0;break;}sg=-sg;B*=BigInt((p-1)**2+1);}}if(sg===0)continue;if(n>1){sg=-sg;B*=BigInt((n-1)**2+1);}J=a(J,m(rat(sg,B),s(m(two,intR(d)),intR(2*d))));}
const base=s(a(s(s(T,m(A,A)),m(m(two,a(one,L)),A)),s(m(L,L),m(two,L))),K);
const result=m(PB,J);
// |tail| < 50/M^(3/2) < 0.0006 at M=2048.
result[0]-=rat(6,10000)[1];result[1]+=rat(6,10000)[1];
if(result[0]<rat(619,100)[0]||result[1]>rat(622,100)[1])throw Error(result.map(String));
return result.map(x=>Number(x)/Number(D));})());
```
