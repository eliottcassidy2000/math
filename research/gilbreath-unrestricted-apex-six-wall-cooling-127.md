# The best odd wall cooling at normalized apex six is 127

Use the [unrestricted 34-gap hot-parent census](https://github.com/eliottcassidy2000/math/blob/79dc55ca6143af100afa2506f95651fa6d2dc34b/research/gilbreath-single-gap18-unrestricted-apex-six-34.md), with exactly one physical gap of 18 and all others at most 16. Its 270,680 reversal classes at normalized apex six have 541,360 distinct orientations: the unique gap 18 cannot sit at the center of an even-length word. For the marked left wall, the orientations must be read separately.

Of those orientations, 99,811 cool odd input 1. The unique orientation with the longest initial odd cooling interval is
```
1878787872787816876545678787878918
```
Its 18 is at position 32. It cools every positive odd input through **127**, and sends 129 to 3. Its control mass is 150, but it cannot use all of that mass to cool an uninterrupted interval. The next largest first-failure values, by mark position, are 121 at position 33 and 63 at position 25. No other position has a first-failure value above seven. In contrast, the stricter 1-or-7 arm language [can cool through 337](https://github.com/eliottcassidy2000/math/blob/0f974bef3f8ae49b547c6cbecd21a94c9038df87/research/gilbreath-cap16-single-gap18-rebuild-both-arms.md) when the apex requirement is dropped. This separates the two objectives on the actual same marked tape.

Append this to the census after `grow` (half-gaps):
```js
const [,H]=grow(6), best={};
let n=0, positive=0;
for(const w of H)if(w.includes("9"))for(const s of [w,[...w].reverse().join("")]){
 n++; let a=Array.from(s,Number),C=[];
 while(a.length){C.push(2*a[0]);a=D(a);}
 let h=1;
 while(C.reduce((x,u)=>Math.abs(x-u),h)===1)h+=2;
 positive+=+(h>1);
 const p=s.indexOf("9")+1;
 if(!best[p]||h>best[p].h)best[p]={h,words:[s]};
 else if(h===best[p].h)best[p].words.push(s);
}
if(n!==541360||positive!==99811||best[32].h!==129||
   best[32].words.join()!=="1878787872787816876545678787878918"||
   best[33].h!==121||best[25].h!==63||
   Object.entries(best).some(([p,v])=>![25,32,33].includes(+p)&&v.h>7))
 throw Error("marked wall census");
```
All sharpness claims are for wheel-admissible words rather than located prime runs.
