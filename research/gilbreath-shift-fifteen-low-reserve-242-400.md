# A sharp shift-15 progression needs 242 or 400 reserves for two or three losses

The cap-109 start **2237808751985868190199316871885288993795783** modulo **279734996817854936178276161872067809674997230** survives two bucket losses with **242 reserves through 1741**, or three with **400 through 2971**. No flag reads are needed. The prior [1,132-class exchange census](https://github.com/eliottcassidy2000/abstract-structures/blob/cfc1e962beed8d1f001dce271ee605581df8b218/abstract-concepts/gilbreath-shift-fifteen-561-seed-sixth-exchange-component.md) found upper bounds 243 and 401. The stronger four-loss witness needs [560 reserves](https://github.com/eliottcassidy2000/math/blob/6b2f372286dbd119ca8ed0e1b1e9a786faee37be/research/gilbreath-shift-fifteen-560-reserves-with-zero-flags.md) and uses a different starting class.

These prices are exact for the displayed start. Its remaining demand is 252 or 410, and at most ten reserves can cover two demanded sites. The replay chooses all ten double hits and fills the remaining demand with singletons. This is an upper bound over all sharp starts, not a proof that no other start can do better. It certifies divisibility, not prime endpoints.

```js
const E=[0,15,32,54,77,92,125,140,155,170],X=Array.from({length:169},(_,i)=>i+1).filter(x=>!E.includes(x));
const S=2237808751985868190199316871885288993795783n,M=279734996817854936178276161872067809674997230n;
const prime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(d=>p%d);
const P=Array.from({length:107},(_,i)=>i+3).filter(prime),Q=Array.from({length:60},(_,i)=>i+110).filter(prime);
const D=X.map(x=>P.filter(p=>(S+2n*BigInt(x))%BigInt(p)===0n).length);
const check=b=>{if(!b)throw Error("reserve certificate")};
check(S%2n===1n && M===P.reduce((a,b)=>a*BigInt(b),2n));
check(E.every(x=>P.every(p=>(S+2n*BigInt(x))%BigInt(p)!==0n)));
check(X.length===161&&Math.min(...D)>=1&&Math.max(...D)===4&&D.reduce((a,b)=>a+b,0)===234&&Q.length===10);
const legal=(p,x)=>E.every(e=>(x-e)%p!==0);
for(const [loss,n,cap] of [[2,242,1741],[3,400,2971]]){
 const d=D.map(c=>Math.max(0,loss+1-c)),I=new Map(X.map((x,i)=>[x,i]));
 check(d.reduce((a,b)=>a+b,0)===n+10);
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
 for(let p=171;B.length<n;p++)if(prime(p)){
  const i=d.findIndex((z,i)=>z&&legal(p,X[i]));check(i>=0);d[i]--;B.push([p,X[i]]);
 }
 check(!d.some(Boolean)&&B.length===n&&B.at(-1)[0]===cap);
 check(B.every(([p,x])=>prime(p)&&legal(p,x))&&new Set(B.map(r=>r[0])).size===n);
 check(X.every((x,i)=>D[i]+B.filter(([p,y])=>(x-y)%p===0).length>=loss+1));
}
```
