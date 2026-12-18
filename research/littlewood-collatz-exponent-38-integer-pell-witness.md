# The exponent-38 Collatz cylinder has genuine integer square marks

The [local calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/f8ef857cf822e4a91a018f049bc77ac1c3e3404a/abstract-concepts/collatz-exponent-38-receipt-passes-every-finite-modulus.md) leaves the exact positive word (2,1,2,3,38), with simultaneous modular square roots but no integer witness. The two marks are in fact simultaneously square over the integers for infinitely many starts. The certificate below specifies a huge witness by continued-fraction convergents and powering; it does not rely on independent local square roots.

Let A=179903630948036, B=246290604621824, C=32527218988728, D=44530220925414, so the squared roots t²=A+Bj and u²=C+Dj give the two marks. Put d=39268272421, N=205067644867, and obtain
```
X²-dY²=N,       t=2Y/3,    u=6X/2^22.
```
Indeed D A-B C=-103354093012968, and eliminating j gives (D/14)t²-2^44 u²=-36N, with D/14=81d. For sufficiency find an integral norm-N point with X=0 mod 2^22, Y=0 mod 3, and Y²=9A/4 mod 7. There is **no need to search another 21 dyadic lifts**: the norm and X=0 mod 2^22 imply Y²=9A/4 mod 2^43 because N+d(9A/4)=0 mod 2^43 and d is odd. Together these give t²=A mod B exactly, since B=7·2^45. Set j=(t²-A)/B; the eliminated identity gives u²=C+Dj exactly. A large enough norm point makes j nonnegative.

## One compressed witness

Write alpha=(b+sqrt(d))/q and take n ordinary continued-fraction steps. If the last complete quotient is m+sqrt(d) and Q,Qprev are the two denominator continuants after n steps, write G(b,q,n)=Q*m+Qprev-Q*sqrt(d). Then use
```
g = G(51669010734, 205067644867, 142464)
U = G(198162, 1, 352160)
X+Y sqrt(d) = g U^(387628 + 7340032 k), k>=0.
```
The norm of G is (-1)^n q: if the denominators of the complete quotients are q_i, the norm of alpha_i-floor(alpha_i) is -q_(i+1)/q_i. Their product is 1/(Q alpha_n+Qprev) by the continuant identities. Both displayed lengths are even, and their terminal denominators are 1, so g and U have norms N and 1. Modulo R=21·2^22, g=(20185136,15323733), U=(37128055,39437028), and g U^387628=(71303168,78565845). In these coordinates X=0 mod 2^22, Y=0 mod 3 and Y=1 mod 7, as required. U^7340032=(1,0) mod R. Both continuants for U are positive; U is a nontrivial real norm-one unit. Consequently |Y| grows without bound along the indicated progression and all sufficiently large k give positive starts on the exact original cylinder. One can also use the conjugate direction if desired.

```js
const d=39268272421n,N=205067644867n,A=179903630948036n,R=21n<<22n;
const md=(x,r=R)=>(x%r+r)%r;
const mul=([a,b],[c,e])=>[md(a*c+d*b*e),md(a*e+b*c)];
const div=(a,b)=>a/b-((a%b!==0n&&(a<0n)!==(b<0n))?1n:0n);
function G(m,q,n){
 if((d-m*m)%q)throw Error('bad discriminant');
 let Q=0n,P=1n;
 for(let i=0;i<n;i++){
   const a=div(m+198162n+(q<0n?1n:0n),q);
   m=a*q-m;
   if((d-m*m)%q)throw Error('inexact quotient');
   q=(d-m*m)/q;
   [Q,P]=[md(a*Q+P),Q];
 }
 if(q!==1n || m!==198162n)throw Error('wrong terminal');
 return [md(Q*m+P),md(-Q)];
}
function pow(u,n){
 let z=[1n,0n];
 for(;n;n>>=1n,u=mul(u,u))if(n&1n)z=mul(z,u);
 return z;
}
const g=G(51669010734n,N,142464),U=G(198162n,1n,352160);
const [X,Y]=mul(g,pow(U,387628n));
if (X%(1n<<22n) || Y%3n || md(Y*Y-9n*A/4n,7n) ||
    md(N+d*(9n*A/4n),1n<<43n) ||
    String(pow(U,7340032n))!=='1,0') throw Error('bad witness');
```

## Scope and archive bridge

This realizes one isolated cheap gap and the exponent-38 successor; it does not realize the whole relaxed cycle or imply Collatz descent. The recurring mechanism in the previous [144 Pell-frieze comparison](https://github.com/eliottcassidy2000/math/blob/3b4fb21f6583bc5e8b6de895555f10c8f6b79d0f/research/littlewood-collatz-pell-frieze-144-and-1440-signed-marks.md) is that a Pell identity supplies an exact *joint* certificate. The first mark again uses the two-halving identity 7x+1=4t². The useful 1440-side lesson is to retain the same named middle mark, as in the [two-halving Pell seams](https://github.com/eliottcassidy2000/math/blob/ceea8cb51071c801c848da62153343cd4f29e65a/research/collatz-144-1440-sharp-two-halving-square-mark-pell-seams.md), rather than multiply independent local counts.
