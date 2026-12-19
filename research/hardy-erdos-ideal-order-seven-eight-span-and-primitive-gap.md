# Ideal stencils at orders seven and eight: exact span and primitive-gap tradeoffs

This closes the reflection handoff after the [span-16 order-six Eisenstein stencil](./hardy-erdos-sixth-order-stencil-eisenstein-span-sixteen.md). In the table, ideal means exponent weight equals the order; repeated sites are allowed. The lists are classical. What is being checked here is exact width, the extra cost of exchanging the sides by a reflection at order seven, and the primitive gaps relevant to using the identity as an abc witness.

| order and model | least span | constant gap | largest gap after gcd removal | density of gap 1 |
|---|---:|---:|---:|---:|
| 7, unrestricted | 84 | 5,145,940,800 | 35,735,700 | 49/2475 |
| 7, sides exchanged by reflection | 102 | 13,967,553,600 | 2,771,340 | 218491/12790800 |
| 8, unrestricted | 50 | 1,210,809,600 | 420,420 | 100096/1576575 |

The first and third pairs are listed in [Caley, §§5.4.2–3](https://dspacemainprd01.lib.uwaterloo.ca/server/api/core/bitstreams/15979d95-3eb1-42e3-8101-ef89e4e9bbbe/content#page=57). The reflected order-seven pair is the classical Gloden solution, recorded by [Borwein, Lisoněk and Percival](https://www.daemonology.net/papers/pte.pdf#page=2). Width and height are different optimization axes. None of these identities settles #367 or #935: the radical estimate still assumes abc, and sparse occupied sites still do not give control at every site in a consecutive block.

## Constant-to-width cutoff

Let two monic degree-d polynomials differ by nonzero C and have all roots in [0,M]. View their roots as level sets 0 and C of a common monic polynomial P, choosing C positive. Between the two extreme roots the d−1 critical points are simple: the derivative of a real-rooted polynomial has one simple zero between consecutive distinct roots (the logarithmic derivative is strictly decreasing there), and a multiple critical point must be at a repeated root. A multiple critical point of the common derivative would therefore be a root at both levels. By Rolle, each of the d monotone intervals has one root at each level, counting a repeated root at a common endpoint for its two intervals. Thus at the d+1 alternating extreme and critical sites, P−C/2 has alternating values with magnitude at least C/2.

The monic Chebyshev polynomial rescaled to [0,M] has sup norm 2(M/4)^d. If C/2 were larger, subtracting that polynomial from P−C/2 would give d zeros in a polynomial of degree at most d−1. Hence C<=4(M/4)^d, without assuming distinct roots.

For d=7 and M<=84 this lies within the published finite list through 5500·3,326,400 in Caley §5.4.2. The only fitting normalized pair is the displayed span-84 one or its reversal:
```
(0,14,16,45,54,73,83) vs. (3,5,28,34,65,66,84).
```
For d=8 and M<=50 the bound is 2,384,185,791.015625, strictly below 2·1,210,809,600. Caley's search theorem excludes every constant below 12000·75,675,600 not divisible by 16·75,675,600 and classifies the first multiple, leaving just
```
(0,4,9,23,27,41,46,50) vs. (1,2,11,20,30,39,48,49).
```
Thus order eight actually fits in a *shorter* interval than ideal order seven. Both order-eight sides are individually symmetric about 25; this does not mean one is the other's reflection.

## Order seven, sides exchanged by reflection

A half-integer center is impossible: the first moment of seven doubled centered coordinates, all odd, cannot vanish. At an integer center assume that the positive maximal coordinate t is in the first list. Nonzero and opposite coordinates are excluded by disjointness. Join two sorted triples to t, matching the first, third, and fifth moments. Exhausting t<=51 gives just (−50,−38,−13,−7,24,33,51) versus its negative.

The structure of that classical example extends the order-six Eisenstein analogy. Break the first list into the zero-sum triple (−38,−13,51) and zero-sum quadruple (−50,−7,24,33). They share p₂=4214 and have opposite p₃=±75582. For a zero-sum list of length at most four, Newton's identities give p₅=(5/6)p₂p₃. Thus the first, third, and fifth moments all vanish, while reflection preserves the even moments. The triple's p₂ is twice the Eisenstein norm 38²+38·13+13². Equality of the quadratic moments is enough only **once** the cubic moments are opposite.

```js
const A=[],key=new Map(),sol=new Set();
function good(a){const t=new Set(a);return !t.has(0)&&!a.some(x=>t.has(-x));}
function K(a){return [a.reduce((s,x)=>s+x,0),a.reduce((s,x)=>s+x**3,0),a.reduce((s,x)=>s+x**5,0)];}
const I=Array.from({length:103},(_,i)=>i-51).filter(Boolean);
for(let i=0;i<I.length;i++)for(let j=i;j<I.length;j++)for(let k=j;k<I.length;k++){
 const a=[I[i],I[j],I[k]];if(!good(a))continue;
 const v=K(a),p=v.join(",");A.push([a,v]);if(!key.has(p))key.set(p,[]);key.get(p).push(a);
}
for(let t=1;t<=51;t++){
 for(const [a,v] of A){
  if(a[0]<=-t||a[2]>t)continue;
  const opp=[-t-v[0],-(t**3)-v[1],-(t**5)-v[2]].join(",");
  for(const b of key.get(opp)??[]){
   if(b[0]<=-t||b[2]>t||a[2]>b[0])continue;
   const c=[...a,...b,t];if(good(c))sol.add(c.join(","));
  }
 }
}
if(A.length!==176902||String([...sol])!=="-50,-38,-13,-7,24,33,51")throw Error("reflection cutoff");
```

## Primitive gap

For a constant gap C the gcd of the two evaluated products is gcd(C,∏(n+a)). At each p^e exactly dividing C, enumerate n modulo p^e and clip the factor's valuation at e. The CRT permits all local minima simultaneously and multiplies the local probabilities of full valuation. This gives the maxima and densities in the table. In particular the longer order-seven witness is better on these two primitive-gap metrics.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function stat(A,B){
 const C=A.reduce((s,x)=>s*x,1)-B.reduce((s,x)=>s*x,1),L=Math.abs(C);
 let rem=L,num=1,den=1,max=L,regs=[];
 for(let p=2;p<=rem;p++)if(rem%p===0){
  let pe=1,e=0;while(rem%p===0){rem/=p;pe*=p;e++;}
  let bot=e,hit=0;
  for(let n=0;n<pe;n++){let v=0;for(const x of A){let u=(n+x)%pe;if(!u){v+=e;continue;}while(u%p===0){u/=p;v++}}if(v>=e)hit++;if(v<bot)bot=v;}
  max/=p**bot;num*=hit;den*=pe;const d=gcd(num,den);num/=d;den/=d;regs.push([p,e,bot,hit,pe]);
 }
 return {L,max,num,den,regs};
}
const got=[stat([0,14,16,45,54,73,83],[3,5,28,34,65,66,84]),stat([-50,-38,-13,-7,24,33,51],[50,38,13,7,-24,-33,-51]),stat([0,4,9,23,27,41,46,50],[1,2,11,20,30,39,48,49])];
if(got.map(({max,num,den})=>[max,num,den].join()).join("|")!=="35735700,49,2475|2771340,218491,12790800|420420,100096,1576575")throw Error("gap");
```

## Independent repeat-inclusive replay at order seven

The extremal roots occur on opposite sides because the monic polynomial is increasing on its two exterior branches in odd degree. Write B for the level 0 roots with outermost right root M. The left extremal root 0 is then on level −C, and C=product(B). Each of the three negative bounded intervals (B_1,B_2), (B_3,B_4), (B_5,M), with indices zero-based, must contain exactly two roots at level −C counting multiplicities. Those intervals must have length at least two. A root at −C is double precisely when the derivative vanishes (the derivative is simple). Enumerating by the known constant divisor and bounding C by the Chebyshev cutoff checked 11,204,493 candidate factorizations, including 2,291,314 at M=84. Only the two orientations of the published pair survive. This check does not discard repeated factors.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
const hits=[],cnt=Array(85).fill(0);
for(let M=1;M<=84;M++){
 const L=3326400/gcd(3326400,M)*M,cut=Math.floor(M**7/4096),B=[];
 function check(C){
  cnt[M]++;
  const A=[0];
  for(let j=1;j<=5;j+=2){
   let f=0;
   for(let x=B[j]+1;x<(j===5?M:B[j+1]);x++){
    let P=1;for(const b of B)P*=x-b;P*=x-M;
    if(P!==-C)continue;
    let d=P/(x-M);for(const b of B)d+=P/(x-b);
    f++;A.push(x);if(!d){f++;A.push(x);}
   }
   if(f!==2)return;
  }
  hits.push({M,C,A,B:[...B,M]});
 }
 function go(P,k,lo,C){
  if(k===1){if(P>=lo&&P<=M-2){B.push(P);check(C);B.pop();}return;}
  const lower=Math.max(lo,Math.ceil(P/(M-1)**(k-1)));
  for(let d=lower;d<M&&d**k<=P;d++)if(P%d===0){
   B.push(d);go(P/d,k-1,d+(k===5||k===3?2:0),C);B.pop();
  }
 }
 for(let C=L;C<=cut;C+=L)go(C/M,6,1,C)
}
const got=hits.map(x=>x.A.join(";")).sort().join("|");if(cnt.reduce((a,b)=>a+b,0)!==11204493||cnt[84]!==2291314||got!=="0;14;16;45;54;73;83|0;18;19;50;56;79;81")throw Error("global order-seven replay");
```
