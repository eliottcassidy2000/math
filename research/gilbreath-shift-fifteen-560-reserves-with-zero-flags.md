# Shift 15: 560 reserves at zero flag reads

Changing the base class improves the previous [561-reserve construction](https://github.com/eliottcassidy2000/math/blob/87de608969b5ad70376e4589cc5d0fc1e049df17/research/gilbreath-shift-fifteen-561-reserves-with-zero-flags.md) to **560 reserve primes through 4289**, with zero reads and resilience to four arbitrary odd-prime-bucket losses. The fixed start class is
```
37846977621435670896899919800050442513621023
mod 279734996817854936178276161872067809674997230.
```
It has 235 base incidences, a one-incidence improvement. All 161 sites have multiplicity at most five, so the requirement of fivefold coverage leaves exactly 570 additional incidences. Only the ten odd primes strictly between 109 and 170 can contribute two incidences each, and the explicit assignment uses all ten. Thus 560 is the exact reserve count for this base class. The bank is independent of reports, so they may all be omitted. For r≥4 bucket losses, the same base attains exactly 161r−84 extra primes by adding one unused singleton per site for each additional loss.

This certificate is unconditional for the composite interior but makes no ten-prime occurrence claim.

```js
const E=[0,15,32,54,77,92,125,140,155,170],X=Array.from({length:169},(_,i)=>i+1).filter(x=>!E.includes(x));
const S=37846977621435670896899919800050442513621023n,M=279734996817854936178276161872067809674997230n;
const prime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(d=>p%d);
const P=Array.from({length:107},(_,i)=>i+3).filter(prime),Q=Array.from({length:60},(_,i)=>i+110).filter(prime);
const D=X.map(x=>P.filter(p=>(S+2n*BigInt(x))%BigInt(p)===0n).length);
const check=b=>{if(!b)throw Error("reserve certificate")};
check(S%2n===1n && M===P.reduce((a,b)=>a*BigInt(b),2n));
check(E.every(x=>P.every(p=>(S+2n*BigInt(x))%BigInt(p)!==0n)));
check(X.length===161&&Math.min(...D)>=1&&Math.max(...D)<=5&&D.reduce((a,b)=>a+b,0)===235&&Q.length===10);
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
for(let p=171;B.length<560;p++)if(prime(p)){
 const i=d.findIndex((z,i)=>z&&legal(p,X[i]));check(i>=0);d[i]--;B.push([p,X[i]]);
}
check(!d.some(Boolean)&&B.length===560&&B.at(-1)[0]===4289);
check(B.every(([p,x])=>prime(p)&&legal(p,x))&&new Set(B.map(r=>r[0])).size===560);
check(X.every((x,i)=>D[i]+B.filter(([p,y])=>(x-y)%p===0).length>=5));
```
