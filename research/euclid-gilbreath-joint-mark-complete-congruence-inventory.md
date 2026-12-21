# Complete congruence-mark inventory of the 20,831,761 edge

Use [Riemann's safe grid](https://github.com/eliottcassidy2000/math/blob/82cabb9145023969f5b5fd94072463957a6677e2/research/riemann-gilbreath-two-million-joint-linear-mark.md), with normalized coordinates x=a/2, y=(b−1)/2, actual (3,0), and five safe points. A report is an affine congruence **through the observed point**, and two reports are distinct only if their Boolean fibers differ on the whole 7×3 grid. Each bad point must be rejected by at least D=2e+f+1 reports. The tests still read the two drivers jointly; this is not a bound on physical band or raw-gap observations.

There are exactly **52 fibers**, including the useless whole grid. Every one is already realized at modulus at most 12. Only two fibers are entirely safe: {(3,0),(6,1)}, first at modulus 10, and {(3,0)}, first at modulus 12.

* One lie needs exactly **four distinct reports**. The smallest max modulus for four is **5**, even though any single good report needs modulus 10. Four witnessing reports (q,u,v), tested as u(x−3)+vy=0 mod q, are (3,0,1),(4,1,0),(4,1,1),(5,1,2). Moduli through 4 allow a five-report solution but no four-report one.
* The maximum no-reread distance is **38**, and attaining it takes exactly **48 distinct reports**. The two bad points (1,2),(5,2) have only 38 possible rejection tests apiece, so 46 reports in their union are mandatory. Two more are needed to bring (0,2) and (6,2) up from distance 36. Adding (2,1,0) and (2,1,1) works.

## Why the inventory is complete

Divide out gcd(q,u,v), so the congruence is primitive. Center the grid at (3,0), giving vectors in [-3,3]×[0,2]. If two accepted vectors are rationally independent, their nonzero determinant is at most 12 in magnitude. It is divisible by the effective modulus: the congruence implies both u and v times that determinant are multiples of q. Thus q<=12.

Otherwise a nontrivial fiber lies on a primitive line Rv. Its intersection with that line is multiples of r v for some positive integer r<=3, since one such nonzero multiple lies on the grid. Choose an integral functional L with L(v)=1. Testing det(v,p)=0 mod 13 and L(p)=0 mod r is equivalent on the grid to membership in that line and selection of every r-th point. Indeed |det(v,p)|<=12; combine the tests into one congruence modulo 13r by CRT. The singleton fiber is already visible modulo 12. Consequently enumeration through 39 proves completeness, and enumeration through 12 attains the full list.

## Replay

```js
const grid=Array.from({length:7},(_,x)=>[0,1,2].map(y=>[x,y])).flat();
const safe=new Set(["2,1","3,0","3,1","4,1","6,1"]);
const bad=grid.filter(p=>!safe.has(p.join(","))),bank=new Map();
for(let q=2;q<=39;q++)for(let u=0;u<q;u++)for(let v=0;v<q;v++){
 const yes=([x,y])=>(u*(x-3)+v*y)%q===0;
 const S=grid.reduce((s,p,i)=>s+(yes(p)?1<<i:0),0);
 if(!bank.has(S))bank.set(S,{q,u,v,b:bad.reduce((s,p,i)=>s+(yes(p)?0:1<<i),0)});
}
const L=[...bank.values()],good=L.filter(o=>o.b===65535);
if(L.length!==52||L.some(o=>o.q>12)||good.map(o=>o.q).join()!=="10,12")throw Error("inventory");
const d=M=>bad.map((p,i)=>M.reduce((s,o)=>s+(o.b>>i&1),0));
const check=(T,K)=>d(T.map(([q,u,v])=>({b:bad.reduce((s,[x,y],i)=>s+((u*(x-3)+v*y)%q===0?0:1<<i),0)}))).every(x=>x>=K);
if(!check([[3,0,1],[4,1,0],[4,1,1],[5,1,2]],3))throw Error("four");
if(!check([[2,1,0],[3,1,1],[3,1,2],[4,1,0],[4,2,1]],3))throw Error("five");
const small=L.filter(o=>o.q<=4);
for(let i=0;i<small.length;i++)for(let j=i+1;j<small.length;j++)
 for(let k=j+1;k<small.length;k++)for(let l=k+1;l<small.length;l++)
 if(d([small[i],small[j],small[k],small[l]]).every(x=>x>=3))throw Error("small modulus");
const weakest=d(L).flatMap((v,j)=>v===38?[j]:[]);
if(weakest.map(j=>bad[j].join()).join(";")!=="1,2;5,2"||Math.min(...d(L))!==38)throw Error("ceiling");
const must=L.filter(o=>weakest.some(j=>o.b>>j&1));
if(must.length!==46||d(must)[bad.findIndex(p=>p.join()==="0,2")]!==36)throw Error("mandatory");
const ext=must.concat(L.filter(o=>o.q===2&&o.u===1));
if(ext.length!==48||Math.min(...d(ext))!==38)throw Error("top witness");
```
The empirical cap and parity profile are still inputs. No conclusion here concerns infinite renewal.
