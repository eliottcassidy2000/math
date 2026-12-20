# Two hidden growing gaps at cap twelve: sharp depth 491

**Proved in the full wheel-admissibility model.** With two potentially unbounded half-gaps and every ordinary gap at most 12 (half-gap cap 6), the largest depth at which both spikes are individually invisible but jointly have positive apex slope is **491**. This closes the two-source optimization left open by the [depth-483 construction](https://github.com/eliottcassidy2000/math/blob/af4ab2f2e270adb1c38d45cf31a22605615efba4/research/euler-gilbreath-cap-twelve-hidden-spike-depth-658.md). It is not an observed consecutive-prime window.

## Only one possible pair above depth 490

By the [exact 164-gap cap-twelve ceiling](https://github.com/eliottcassidy2000/math/blob/1e04ee018f772adc5122b5f668ee1653632d70a7/research/euler-gilbreath-cap-twelve-exact-164-wheel-fence.md), write the three ordinary arm lengths as \(a,b,c\le164\). A cone using all these inputs has depth \(t=a+b+c+1\le493\), and spike offsets \(a\) and \(a+b+1\). A singleton positive spike contributes a slope at the apex exactly when its offset is a bitwise subset of \(t\), since its slope dynamics is Pascal XOR. At \(t=493\), all three arms have length 164 and at least one spike is visible. At \(t=492\), one arm loses one gap and the other two are full; each of the three placements again has a visible spike. At \(t=491\), enumerating the six deficit-two triples leaves just \((164,162,164)\), with offsets \((164,327)\), with both invisible. The bit checks are included in the replay.

## Positive slope at the surviving pair

Use the same 164-gap word \(W\) as the cited three-source construction. Take it at full length on both outer arms and keep its first 162 gaps in the middle. Let the successive starting positions of these three copies be spaced by \(13H\) and \(46H\), in half-gap coordinates. Choose \(H\) large and divisible by all odd wheel primes up to the number of endpoints. Then every reduced word reads only a subset of the same marked offsets of \(W\) at those primes: a whole shift is zero there. Larger primes cannot be exhausted by the number of marked endpoints, and parity is automatic in the unnormalized prime-coordinate offsets. Separate fixed large multiples of the same modulus can be used when suppressing growth in one spike, without changing any slope or destroying wheel admissibility.

The exact affine difference replay gives slope 2, intercept \(-1902841492045665852\) for the joint direction \((13,46)\), and slope zero for each singleton. The displayed threshold in the replay is only a sufficient bound for stabilization of all internal signs. Thus the full spike interaction reaches the only hidden pair allowed at that depth, and no larger depth can have both singleton slopes zero.

This is the same distinction between a public count and a named mixed register as the [beyond-single-channel tournament clock](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/research/tournament-clock-hidden-mass-mixed-jet-order.md). The cap-ten optimum and cap-twelve optimum should not be conflated. The construction supplies no prime adjacency and does not contradict the leading-one conjecture.

## Exact replay

```js
const W=[..."21234351231623313665121563642135631243654623421215612613534335343545315451632316512165154362361212432634321542135615342123343356312453124635135151515363346323421212"].map(Number);
const S=[0];for(const x of W)S.push(S.at(-1)+x);
for(let p=3;p<=165;p+=2){
 let prime=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){prime=false;break;}
 if(prime&&new Set(S.map(x=>x%p)).size===p)throw Error("wheel");
}
const pass={};
for(let t=491;t<=493;t++){
 pass[t]=[];
 for(let a=0;a<=164;a++)for(let b=0;b<=164;b++){
  let c=t-1-a-b;if(c<0||c>164)continue;
  let j=a+b+1;if((a&t)!==a&&(j&t)!==j)pass[t].push([a,b,c]);
 }
}
if(String(pass[491])!=="164,162,164"||pass[492].length||pass[493].length)throw Error("depth");
function go(weights){
 let a=[164,162,164].flatMap((n,i)=>{const g=W.slice(0,n);return [...g.map(v=>[0,BigInt(v)]),...(i<weights.length?[[weights[i],-BigInt(g.reduce((a,b)=>a+b,0))]]:[])];}),H=0n;
 while(a.length>1)a=a.slice(1).map(([s,b],i)=>{const[t,c]=a[i],u=s-t,v=b-c;if(u){const h=(v<0n?-v:v)/BigInt(Math.abs(u));if(h>H)H=h;}return u<0||u===0&&v<0n?[-u,-v]:[u,v];});
 return [a[0][0],String(a[0][1]),String(H+1n)];
}
if(go([13,46]).join()!=="2,-1902841492045665852,1793274826827194429"||go([13,0])[0]||go([0,46])[0])throw Error("slope");
console.log(pass,go([13,46]));
```
