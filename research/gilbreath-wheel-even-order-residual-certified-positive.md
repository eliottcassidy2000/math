# The even interaction-order residual is strictly positive

[Euler's entire correction](https://github.com/eliottcassidy2000/math/blob/e0acf4c3f3395647b893f96516b0fe5a68bf6241/research/euler-gilbreath-wheel-interaction-entire-correction.md) leaves the value at z=−1 after the independent product vanishes at the prime 2. The [certified Stieltjes brackets](https://github.com/eliottcassidy2000/math/blob/a5f21560fa6ed55919857638b38a42bfb71fe33a/research/euler-gilbreath-wheel-stieltjes-certified-remainder.md) and [positive exact grid remainder](https://github.com/eliottcassidy2000/math/blob/4cb94f937070a8ea12cfca79f0170ce14c05eff7/research/gilbreath-wheel-grid-exact-alias-and-positive-remainder.md) now certify

    0.0895 < B_entire(−1) < 0.1079.

Thus the even-order Fourier energy ultimately exceeds odd-order energy by a nonzero finite amount, despite exact parity balance in the independent main term. The claim is for unnormalized harmonic wheel energy, not actual prime-gap frequencies.

## Pair the prime 2 before estimating

Put ℓ=log 2, K=ζ(2)−1, α_p=(p−1)^(-2) for odd primes, and write

    E(d)=−log²d+2log d+B₀+R(d).

Here R(d)>0 decreases and R(d)≤3ζ(2)/d. Expand the primitive-grid correction by Möbius inversion. At z=−1 the squared-prime factor for the p=2 coordinate is 1, so its two contributions combine as 2E(d)−E(2d) on odd d. On the odd primes the signed divisor functional has local absent weight 1+α_p and present weight −α_p. Each pair sums to one. Thus its first log moment is −A and its second is A²−T, where

    A=Σ_(p odd) α_p log p,
    T=Σ_(p odd) α_p(1+α_p) log² p.

The remainder half of the same calculation uses

    P₊=∏_(p odd)(1+α_p),    Q(d)=2R(d)−R(2d),
    Z=Σ_(d odd squarefree) μ(d) Q(d)/∏_(p|d)((p−1)²+1).

Inserting the log moments and B₀=E(1)−R(1)=−K−R(1), the exact answer is

    B_entire(−1)= T−A²−2(1+ℓ)A+ℓ²−2ℓ−K−R(1)+P₊ Z.

The normalization signed at 2 was performed before any truncation. A direct finite parity difference at tiny primorials can have the opposite sign; at R=2 it is −F(1/2).

## Explicit certification

Compute A,T,P₊ through prime 200,000. Their positive tails are bounded by 0.00007, 0.0009 and a multiplicative factor 1.000006, respectively: compare with the corresponding integrals over all integers, using log(t+1)≤log t+1/t.

For Z keep d≤2048. Since R is positive decreasing, 0<Q(d)≤π²/d. The absolute tail is at most

    π² P₊ ∏_(p odd)(1+α_p sqrt(p)) / 2048^(3/2) < 0.0006

even if estimating P₊ Z rather than Z. The product bound follows by replacing odd primes p by all 2n+1≥3, using √(2n+1)≤√(3n). Evaluate R(d) by the rational Stieltjes bracket on its Bernoulli part and the convergent digamma series on its marked part (at d=1 the latter is exact). The replay uses directed fixed-point rounding, elementary rational zeta tails, and an interval logarithm from the arctanh series. It returns approximately [0.0895809,0.1078475], rounded outward in the displayed result.

The proof reads the parity bit as a signed gluing at one prime, then keeps the tail singularity separate from the positive remainder. The sign is not obtainable by summing a divergent inverse-grid expansion.

## Interval replay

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
const result=a(s(base,intR(1)),m(PB,J));
// |tail| < 50/M^(3/2) < 0.0006 at M=2048.
result[0]-=rat(6,10000)[1];result[1]+=rat(6,10000)[1];
if(result[0]<rat(8,100)[0]||result[1]>rat(12,100)[1])throw Error(result.map(String));
return result.map(x=>Number(x)/Number(D));})());
```
