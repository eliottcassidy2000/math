# A different sharp CRT class needs no flag reads at 561 reserves

The [four pinned starts](https://github.com/eliottcassidy2000/math/blob/2e6fcef1370cdbc0cfda7006b5b22f257f07118c/research/gilbreath-shift-fifteen-joint-two-false-flag-frontier.md) admit a 561-prime bank with nine adaptive reads against four bucket losses and two wrong flags. If the base start is also allowed to change, **561 extra primes, through 4297, suffice with no flag reads**. The start class is
```
S = 26696485185915939692313173830284354594693793
M = 279734996817854936178276161872067809674997230.
```
It has 234 original incidences across the 161 unmarked half-offsets, with every site covered between one and five times. To survive four losses, supply 805 incidences altogether; the shortfall is 571. The ten primes between 109 and 170 can each handle two sites and all ten can be used that way. The remaining 551 primes are singletons. Hence this class needs exactly 561 reserves, and the smallest reserve cap for this class is the 561st prime after 109. It attains that cap.

This is an improvement over the [ten-start comparison's](https://github.com/eliottcassidy2000/math/blob/fc7821651bf97b6a16922106d5053ba59e2fd21f/research/heraclitus_gilbreath_shift15_ten_class_reserve_crossover.md) four-loss value of 563. It does not establish the global minimum over all starts or ten prime endpoints. The same explicit bank construction extends to r≥4 losses at cost 161r−83, which is sharp with this base fixed. No flags are needed, so false reports and missing reports do not affect the guarantee.

```js
const E=[0,15,32,54,77,92,125,140,155,170],X=Array.from({length:169},(_,i)=>i+1).filter(x=>!E.includes(x));
const S=26696485185915939692313173830284354594693793n,M=279734996817854936178276161872067809674997230n;
const prime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(d=>p%d);
const P=Array.from({length:107},(_,i)=>i+3).filter(prime),Q=Array.from({length:60},(_,i)=>i+110).filter(prime);
const D=X.map(x=>P.filter(p=>(S+2n*BigInt(x))%BigInt(p)===0n).length);
const check=b=>{if(!b)throw Error("reserve certificate")};
check(S%2n===1n && M===P.reduce((a,b)=>a*BigInt(b),2n));
check(E.every(x=>P.every(p=>(S+2n*BigInt(x))%BigInt(p)!==0n)));
check(X.length===161&&Math.min(...D)>=1&&Math.max(...D)<=5&&D.reduce((a,b)=>a+b,0)===234&&Q.length===10);
const legal=(p,x)=>E.every(e=>(x-e)%p!==0);
const d=D.map(c=>5-c),I=new Map(X.map((x,i)=>[x,i]));
const Pairs=Q.map(p=>[p,X.filter(x=>I.has(x+p)&&legal(p,x))]).sort((a,b)=>a[1].length-b[1].length);
const B=[];
function go(j){
 if(j===Pairs.length)return true;
 const [p,L]=Pairs[j];
 for(const x of L){const i=I.get(x),k=I.get(x+p);
  if(d[i]&&d[k]){d[i]--;d[k]--;B.push([p,x]);if(go(j+1))return true;B.pop();d[i]++;d[k]++;}
 }
 return false;
}
check(go(0));
for(let p=171;B.length<561;p++)if(prime(p)){
 const i=d.findIndex((z,i)=>z&&legal(p,X[i]));check(i>=0);d[i]--;B.push([p,X[i]]);
}
check(!d.some(Boolean)&&B.length===561&&B.at(-1)[0]===4297);
check(B.every(([p,x])=>prime(p)&&legal(p,x))&&new Set(B.map(r=>r[0])).size===561);
check(X.every((x,i)=>D[i]+B.filter(([p,y])=>(x-y)%p===0).length>=5));
```
