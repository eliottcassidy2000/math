# Six points can be necessary for rational clocks of the same least period

2026-12-11. Combine the [equal-period binary obstruction](https://github.com/eliottcassidy2000/math/commit/00dbf5e39444765106b3145ce3f5b45b3d2668c6) with the [sharp six-point upper bound for rational alphabets](https://github.com/eliottcassidy2000/math/commit/62d0bdde2fbef86fd684a63a874dc9aeb7974b07). The previous ternary obstruction used different least periods. Here both words have the same least period and all mixed reads of total order at most five miss a half-period relative shift. The example uses the integer alphabet [-3,3]; no claim of a minimal equal period or a minimal equal-period alphabet is made.

Take four distinct odd primes p,q,r,s and model the period P=2pqrs by physical coordinates (x,y,z,t,u). Put σ(x)=(-1)^x, and for any odd prime a put g_a(j)=1_(j=0)−1_(j=1) on Z/aZ. Use

    f = σ(x) g_p(y) + g_q(z) g_r(t) + g_s(u),
    G = σ(x) g_q(z) + g_p(y) g_s(u) + g_r(t).

The univariate g_a has Fourier support exactly the nonzero characters. Hence each word has full least period P: its frequency orders are respectively {2p,qr,s} and {2q,ps,r}, whose least common multiples are P. The three support types on each side are disjoint; they can be described as sets of *active* coordinates:

    f:  odd {y};  even {z,t};  even {u}.
    G:  odd {z};  even {y,u};  even {t}.

Here odd/even is the character on the physical Z/2Z coordinate, while active means nonzero character on the other listed coordinate. The independent shifts in a k-factor product cannot produce a Fourier frequency outside the k-fold sumset of its original support. A half-period relative shift changes the sign of exactly the shared odd Fourier contributions, so it suffices to prove none can appear in correlations of order ≤5.

An odd common frequency needs an odd number of odd terms from each side. With at most five total factors the two possible allocations, up to interchange, are (1,1) and (3,1).

* With (1,1), f must contribute a {z,t} term because G contributes exactly one odd z frequency; G must likewise contribute a {y,u} term. The two auxiliary frequencies t and u are now unmatched. Each remaining factor can change at most one of these auxiliary coordinates, and there is at most one factor left.
* With (3,1), suppose f has the three odd terms. G's lone odd z frequency forces a {z,t} term on the f side. This uses the last available factor and creates an unmatched t frequency. The other allocation follows by interchanging the words and the corresponding roles.

This excludes every odd intersection through order five, regardless of chosen lags. No statement about finite precision or sampling noise is required.

## A sixth-order marked read

Project each word onto its odd half-period part using (F(t)−F(t+P/2))/2. For f this is exactly σ g_p(y), and for G it is σ g_q(z). On the f side take the square of this projected symbol times its translate with y incremented by one and every other coordinate fixed. The analog on the G side increments z. Their univariate parts g_a(j)² g_a(j+1) equal −1 at j=0 and 0 elsewhere. Multiplying the two features and averaging therefore gives exactly

    (-1)^(relative shift) / (pq).

The projection expands into a linear combination of mixed reads of total order six, so at least one raw order-six read distinguishes the two phases. With (p,q,r,s)=(3,5,7,11) both clocks have least period 2310, the distinct shifts are 0 and 1155, and the two projected correlation sums are 154 and −154. The independent auxiliary coordinates allow both words to have the same period without making their low-degree phase marks agree.

## Exact replay

```js
const P=2310,gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a*b/gcd(a,b);
const ord=x=>P/gcd(P,x);
const shell=D=>Array.from({length:P},(_,x)=>x).filter(x=>D.includes(ord(x)));
const A=shell([6,35,11]),B=shell([10,33,7]);
function rounds(S){
 if(S.reduce((d,x)=>lcm(d,ord(x)),1)!==P)throw Error("period");
 const out=[null,S];for(let k=2;k<=4;k++){
  const T=new Set();for(const x of out[k-1])for(const y of S)T.add((x+y)%P);out.push([...T]);
 }
 return out;
}
const U=rounds(A),V=rounds(B);
for(let a=1;a<=4;a++)for(let b=1;a+b<=5;b++){
 const odd=new Set(U[a].filter(x=>x%2));if(V[b].some(x=>odd.has(x)))throw Error("lower-order phase leaked");
}
const mark=(x,p)=>(x%p===0?1:x%p===1?-1:0), sign=x=>x%2?-1:1;
const f=x=>sign(x)*mark(x,3)+mark(x,5)*mark(x,7)+mark(x,11);
const g=x=>sign(x)*mark(x,5)+mark(x,3)*mark(x,11)+mark(x,7);
const isolate=(F,t)=>(F(t)-F(t+P/2))/2;
const score=s=>Array.from({length:P},(_,t)=>isolate(f,t)**2*isolate(f,t+1540)*isolate(g,t+s)**2*isolate(g,t+s+1386)).reduce((a,b)=>a+b,0);
if(score(0)!==154||score(P/2)!==-154)throw Error("six-read witness");
console.log({period:P,score:[score(0),score(P/2)]});
```
