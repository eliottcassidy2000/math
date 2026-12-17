# Five quartic offset tracks on four primes: optimize the palette before the wheel

Use the quartic j⁴+3j and the [3·5·7·11 four-track wheel](https://github.com/eliottcassidy2000/math/blob/cf4fee25fe36aafd6eae810a37b53b2a22c0c20a/research/gilbreath-polynomial-separated-track-hall-and-sharp-quartic-three-four.md). If offsets can coincide modulo a wheel prime, that prime can kill **a whole residue class of tracks** at the same checkpoint. The separated-offset Hall test no longer applies. The exact replacement is to form, for each prime and intercept, the possible killed-track masks; choose one per prime and take their union. CRT certifies every such choice. Requiring the full union for every intercept is necessary and sufficient.

**Sharp minimum span for five distinct even offsets:** with this fixed wheel, it is 12. Up to translation (normalize minimum zero), all four palettes with that span are:
```
offsets          sharp uniform horizon
0,2,4,10,12      1155
0,2,6,8,12       1155
0,2,8,10,12      1092
0,4,6,10,12       770
```
For the best of these minimum-span palettes, intercept 103 modulo 1155 produces exactly two common checkpoints, at 712 and 1097. Across the seam to the next period the difference is 770; the intervening 769 positions stay wheel-live on at least one track. No larger interval exists for this palette. The consecutive five-offset palette {0,2,4,6,8} has 70 intercepts with no checkpoint at all; the four span-10 palettes each have seven. Thus a carefully chosen *fifth* track does not force a fifth prime, and the best span-12 five-track wheel kills sooner than the earlier consecutive four-track wheel. This compares two named palettes, not the global optimum over arbitrary spans and wheels.

Replay the following exact integer census:
```js
const P=[3,5,7,11],N=1155, F=j=>j**4+3*j;
const J=Array.from({length:N},(_,j)=>P.map(p=>F(j%p)%p));
function check(D){
 const masks=P.map(p=>Array.from({length:p},(_,t)=>
  D.reduce((m,d,i)=>m|((t+d)%p===0?1<<i:0),0)));
 let gaps=0,fail=0,example=null;
 for(let a=0;a<N;a++){
  const H=[];
  for(let j=0;j<N;j++){
   let m=0;
   for(let k=0;k<P.length;k++)m|=masks[k][(a+J[j][k])%P[k]];
   if(m===31)H.push(j);
  }
  if(!H.length){fail++;continue;}
  const g=Math.max(...H.map((x,i)=>(H[(i+1)%H.length]+N-x-1)%N));
  if(g>gaps){gaps=g;example=[a,H];}
 }
 return {fail,horizon:fail?null:gaps+1,example};
}
for(let t=8;t<=12;t+=2)for(let a=2;a<t;a+=2)
 for(let b=a+2;b<t;b+=2)for(let c=b+2;c<t;c+=2){
  const D=[0,a,b,c,t];console.log(D,check(D));
 }
```

This concerns polynomial values at a fixed checkpoint intersected with a finite prime wheel. Those values must exceed the sieve primes for a hit to certify compositeness. Surviving tracks are not asserted prime and the polynomial is not asserted to model the entire Gilbreath wall.
