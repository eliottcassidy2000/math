# The even-order advantage first appears at the 30-wheel

The [positive limiting parity residual](https://github.com/eliottcassidy2000/math/blob/8d9088fae1a8d5cb5978cd39fe9e3dac49f6895b/research/gilbreath-wheel-even-order-residual-certified-positive.md) has a small finite precursor. The first primorial wheel where even interaction orders carry more Fourier energy than odd orders is **30**, not a wheel one must take to a large cutoff.

For any wheel divisible by 2, the independent product vanishes at the parity read z=−1. The signed log moments and prime-2 pairing in the linked proof are finite identities as well: restrict the odd-prime products and sums to primes dividing R, and include *every* odd squarefree divisor of R. There is no omitted prime or divisor tail. The same Stieltjes inequalities enclose the individual R(d) terms with directed rounding. The resulting safe outward bounds for the even-minus-odd energy are

| wheel R | lower bound | upper bound |
|---:|---:|---:|
| 2 | −0.09933 | −0.08693 |
| 6 | −0.01828 | −0.00380 |
| 30 | 0.00294 | 0.01806 |

The trivial wheel has both energies zero. At 30 the bound uses only the four odd divisors 1,3,5,15, evaluated at d and 2d. This certifies the first positive primorial, not monotonicity of the finite parity difference. Like the limiting result, it concerns harmonic wheel Fourier energy, not prime adjacency.

## Directed-rounding replay

The interval primitives below are from the linked proof; the finite loop enumerates exactly the divisors required.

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
const rows=[];
for(const primes of [[],[3],[3,5]]){
 let A=zero,T=zero,PB=one,ds=[[1,1n,1]];
 for(const p of primes){
  const al=rat(1,(p-1)**2),l=log(p);
  A=a(A,m(al,l));T=a(T,m(m(al,a(one,al)),m(l,l)));PB=m(PB,a(one,al));
  ds=ds.concat(ds.map(([d,b,sg])=>[d*p,b*BigInt((p-1)**2+1),-sg]));
 }
 let J=zero;
 for(let [d,b,sg] of ds)J=a(J,m(rat(sg,b),s(m(two,intR(d)),intR(2*d))));
 const base=s(a(s(s(T,m(A,A)),m(m(two,a(one,L)),A)),s(m(L,L),m(two,L))),K);
 const x=a(s(base,intR(1)),m(PB,J));
 rows.push(x);
}
if(rows[0][1]>=0n||rows[1][1]>=0n||rows[2][0]<=0n)throw Error("sign");
return rows.map(x=>x.map(y=>Number(y)/Number(D)));})());
```
