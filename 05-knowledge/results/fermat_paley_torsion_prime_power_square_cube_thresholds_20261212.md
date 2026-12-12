# Exact square and cube thresholds for delayed Paley torsion

2026-12-12. The [prime-field criterion](fermat_paley_quartet_first_prime_arbitrary_dyadic_torsion_collision_20261212.md) and [Lagrange's prime-power criterion](https://github.com/eliottcassidy2000/math/commit/42561b6a6b1a4affa2f222304aa73e5ebde0562b) permit a sharper decomposition: the earliest nonsquare proper power is an exact cube, and every square field faces a considerably larger geometric threshold.

Fix B=2^r, r≥3. A collision means two K4 Paley cards with the same Frobenius polynomial, both full at rational B/2-torsion, only one full at rational B-torsion. For q=p^f the exact conditions are q≡1 mod B and an integer s≥1 with

    (q+1−s B²)^2 < 4q       and       p does not divide q+1−s B².       (1)

For ordinary traces this follows from [Voloch's classification](https://www.numdam.org/item/BSMF_1988__116_4_455_0/) and the pole argument of the prime-field proof. For necessity, a possible supersingular trace is constrained by [Waterhouse, Theorem 4.1](https://archive.numdam.org/item/10.24033/asens.1183.pdf#page=17). Here the trace is 2 mod B and q≡1 mod 8; zero, the odd traces ±√q in square order, and the characteristic-three odd-degree exceptions are excluded. The only remaining supersingular case is ±2√q. Its scalar Frobenius gives a fixed group, so it cannot produce a collision. Thus (1) is valid for every odd prime-power order.

## The earliest nonsquare proper power is exactly a cube

Let P_B be the smallest prime congruent to 1 modulo B. If f>1 is odd and p^f≡1 modulo B, then p≡1 modulo B, since odd powering is invertible on the finite 2-group (Z/B)^×. Consequently every nonsquare proper power has order at least P_B³.

Conversely at q=P_B³ take

    A = 3P_B−1,
    M = (P_B−1)^2(P_B+2).

The trace is ordinary and M is divisible by B². The Hasse inequality is strict because

    4P_B³−(3P_B−1)² = (P_B−1)^2(4P_B−1)>0.

So (1) guarantees a literal collision there. This gives the exact minimum in the nonsquare proper-power class without an exhaustive power search.

## A square field pays a quartic-in-B threshold

Write q=U² with U an odd prime power. Because U²≡1 mod B, write U=mB/2+ε with ε=±1. The strict Hasse test says that s is an integer strictly between

    (U−1)^2/B² and (U+1)^2/B².

One endpoint is m²/4. If ε=−1 the interval extends downward by 2m/B−4/B²; if ε=+1 it extends upward by 2m/B+4/B². For even m the endpoint is integral and the first possible nonendpoint is distance one. For odd m the endpoint is an integer plus one quarter; the respective distances down and up are one quarter and three quarters.

When B≥16, the first possible integer U (before requiring it to be a prime power) is therefore

    U_min = B²/16 + B/2 − 1,

corresponding to m=B/8+1, ε=−1. To see minimality, m≤B/8 even has interval length less than one, and m≤B/8 odd is already ≤B/8−1 and has interval length less than a quarter. At m=B/8+1 the downward interval has length strictly greater than a quarter and contains s=(m²−1)/4. Here A=B²/8−B+2 is coprime to U_min: any common odd divisor divides 2U_min−A=2B−4, hence B−2, but 16U_min=B²+8B−16≡4 modulo B−2. So if U_min is a prime power, it attains the exact first square-field order. For B=8 the same calculation starts instead at U_min=11.

In particular properly square fields cost at least (B²/16+B/2−1)² for B≥16, and any proper prime power costs at least (B+1)³ for B≥256, since the square bound then exceeds the universal cube lower bound. This strengthens the structural separation between field degree and torsion depth. It does not prove the earliest field is prime for every r.

## Small thresholds and concrete cards

The exact first square-field orders for B=8,16,32 are 121,529,6241, respectively. In F529, represented by a+b z over F23 with z²=5, the K4 cards {0,15,11,13+7z} and {0,11,22,12} both have 512 points. Their groups are C8×C64 and C16×C32, so their common rational 8-layer splits at 16. The replay finds and verifies square-field cards at all three of these orders. Comparison of the first square, first nonsquare proper power, and first prime confirms the prime wins in each case r=3 through r=12. This is a finite census, distinct from the exact all-r three-way test.

The replay separately checks square thresholds, prime criteria and literal point counts and doubling over quadratic fields. The statement is about finite Frobenius and graph readout, not an absolute shtuka.

```js

const pm=n=>{if(n<2)return 0;let z=n;for(let p=2;p*p<=z;p++)if(z%p===0){while(z%p===0)z/=p;return z===1?p:0;}return z;};
const prime=n=>pm(n)===n;
function HasseSquare(U,p,B){const q=U*U,Z=B*B;
 const lo=Math.floor((U-1)**2/Z)+1,hi=Math.ceil((U+1)**2/Z)-1;
 for(let s=Math.max(lo,1);s<=hi;s++){const M=s*Z,A=q+1-M;if(A%p!==0)return {q,U,p,s,A};}
 return null;
}
function firstSquare(r){
 const B=2**r,d=B/2;let tests=0;
 for(let m=1;;m++)for(const sg of [-1,1]){const U=m*d+sg, p=pm(U);tests++;
  if(!p)continue;const out=HasseSquare(U,p,B);if(out)return {...out,m,sg,tests};
 }
}
function firstCube(r){
 const B=2**r;for(let p=B+1;;p+=B)if(prime(p))return {q:p**3,p,A:3*p-1,M:(p-1)**2*(p+2)};
}
function primeFirst(r){
 const B=2**r,Z=B*B;
 for(let p=(B-1)**2;;p+=B){
  const s=Math.max(1,Math.round((p+1)/Z)),A=p+1-s*Z;
  if(A*A<=4*p&&prime(p))return p;
 }
}
for(let r=3;r<=12;r++){
 const B=2**r,S=firstSquare(r),C=firstCube(r),p=primeFirst(r),bound=r===3?11:B*B/16+B/2-1;
 if(S.U<bound)throw Error("square bound");
 console.log({r,p,S,C,min:Math.min(p,S.q,C.q),bound});
}

function squareCards(p,r,M){
 const q=p*p,B=2**r, md=x=>(x%p+p)%p,R=new Uint8Array(p);
 for(let y=1;y<p;y++)R[y*y%p]=1;
 const v=R.findIndex((r,i)=>i>0&&!r),I=new Uint32Array(p);
 I[1]=1;for(let x=2;x<p;x++)I[x]=md(-Math.floor(p/x)*I[p%x]);
 const add=(x,y)=>md(x%p+y%p)+p*md(Math.floor(x/p)+Math.floor(y/p));
 const neg=x=>md(-x%p)+p*md(-Math.floor(x/p)), sub=(x,y)=>add(x,neg(y));
 const mul=(x,y)=>{
  const a=x%p,b=Math.floor(x/p),c=y%p,d=Math.floor(y/p);
  return md(a*c+v*b*d)+p*md(a*d+b*c);
 };
 const inv=x=>{const a=x%p,b=Math.floor(x/p),z=I[md(a*a-v*b*b)];if(!z)throw Error("zero inverse");return md(a*z)+p*md(-b*z);};
 const sq=new Int8Array(q).fill(-1);sq[0]=0;for(let x=1;x<q;x++)sq[mul(x,x)]=1;
 const out=[null,null];let tried=0;
 for(let l=2;l<q&&out.some(x=>!x);l++){
  if(sq[l]!==1||sq[sub(1,l)]!==1)continue;tried++;
  const f=x=>mul(mul(x,sub(x,1)),sub(x,l)),F=Array.from({length:q},(_,x)=>f(x));
  const N=q+1+F.reduce((s,x)=>s+sq[x],0);
  if(N!==M)continue;
  const dbl=x=>{if(x<0||!F[x])return -1;const b=add(1,l),y=add(sub(mul(3,mul(x,x)),mul(2,mul(b,x))),l);
   return sub(add(mul(mul(y,y),inv(mul(4,F[x]))),b),mul(2,x));};
  let a=1,b=1;
  for(let x=0;x<q;x++)if(sq[F[x]]>=0){
   let z=x;for(let j=0;j<r-1;j++)z=dbl(z);
   if(z<0)a+=1+sq[F[x]];if(dbl(z)<0)b+=1+sq[F[x]];
  }
  const key=a===B*B/4&&b===B*B?1:a===B*B/4&&b===B*B/2?0:-1;
  if(key<0||out[key])continue;
  let pole=0;while(pole<q&&!(sq[pole]===1&&sq[sub(pole,1)]===1&&sq[sub(pole,l)]===1))pole++;
  if(pole===q)throw Error("no pole");
  const card=[0,inv(neg(pole)),inv(sub(1,pole)),inv(sub(l,pole))];
  for(let i=0;i<4;i++)for(let j=0;j<i;j++)if(sq[sub(card[i],card[j])]!==1)throw Error("not K4");
  let points=q+2;for(let x=0;x<q;x++)points+=sq[card.reduce((w,y)=>mul(w,sub(x,y)),1)];
  if(points!==M)throw Error("twisted");
  out[key]={l,pole,card,a,b};
 }
 if(out.some(x=>!x))throw Error("missing pair");
 return {p,v,q,r,M,tried,out};
}
for(const [p,r,M] of [[11,3,128],[23,4,512],[79,5,6144]])console.log(squareCards(p,r,M));

```
