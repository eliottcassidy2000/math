# The best frozen shift-15 backup class changes at four erased buckets

Compare **ten distinct published** sharp cap-109 base classes: the six starts in [Shannon's scan](https://github.com/eliottcassidy2000/math/blob/ee3ffb28c22ff47fce361cab9e56bafae97410b5/research/code/gilbreath-nine-shift15-six-class-scan.cpp), the five starts in [Parmenides's frozen-core census](https://github.com/eliottcassidy2000/abstract-structures/blob/b448efab8be57e968a8cef516d957b4822a9ed01/abstract-concepts/gilbreath-nine-gap-rainbow-completion-and-new-sharp-classes.md), and the [100-prime reserve class](https://github.com/eliottcassidy2000/math/blob/f5fdb6146f472dc8e3c1774f5821338669f46f94/research/gilbreath-nine-gap-sharp-base-cover-with-100-odd-prime-reserves.md), with duplicates removed. All ten were checked to clear the same 161 interior half-offsets while avoiding the ten marked endpoints. This is an exact comparison **within the displayed pool**, not a census of all possible cap-109 residue assignments.

| Arbitrary odd-prime buckets erased | Fewest extra primes in pool | Least cap | Number of tied base classes |
|---:|---:|---:|---:|
| 1 | 100 | 727 | 1 |
| 2 | 246 | 1777 | 1 |
| 3 | 404 | 3019 | 3 |
| 4 | **563** | **4337** | 2 |
| 5 | **724** | **5717** | 2 |

The winner for one or two losses has 110 singly-covered sites. At four losses it takes **565** primes, not the pool optimum 563. The winners then are starts **105444218720505187697860336410884988326952133** and **115744111070402560080508270757486291531965543**. Their base multiplicities differ, but after three losses their optimal reserve counts agree. For every r≥4 their count is **161r−81**; the earlier winner's is **161r−79**. They have 232 original divisor incidences rather than 230, concentrated at higher multiplicities, even though they leave one or two additional singly-covered sites. Their one-loss costs are 103 and 104: eight useful double-hit primes versus ten in the one-loss winning class.

### Exact comparison rule

For each x put d(x)=max(0,r+1−c(x)), where c(x) is the count of original supplying buckets. This is the additional multiplicity demanded at x; parity remains pinned. Any new prime below 170 can pay two units only by pairing demand sites whose difference is that prime and whose residue avoids the marked offsets. Assign representative supplying buckets to the d(x) units at each site. The double-bucket assignments form a matching with a different prime per pair and per-vertex capacity d(x). Every remaining bucket pays at most one unit, and primes above 170 can never pay two. Hence the exact lower bound is total deficit minus the maximum number of such pairs. The replay finds this maximum, assigns every unused early prime to a legal remaining singleton, and exhausts the rest on increasing primes above 170. This proves both the count and the cap, because the first required number of primes >109 is used. For r≥5 every class has reached its linear deficit regime, since no original multiplicity exceeds six, and the first ten pairs remain available; the r=4 check establishes the same winners at the transition. Nothing here proves a ten-prime packet.

```js
function cost(S,rr){
 const E=[0,15,32,54,77,92,125,140,155,170], X=Array.from({length:169},(_,i)=>i+1).filter(x=>!E.includes(x));
 const isPrime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(d=>p%d);
 const P=Array.from({length:109},(_,i)=>i+1).filter(p=>p>2&&isPrime(p)), Q=Array.from({length:60},(_,i)=>110+i).filter(isPrime);
 const val=(p,x)=>(S+2n*BigInt(x))%BigInt(p)===0n;
 if(E.some(e=>P.some(p=>val(p,e))))throw Error("guard");
 const c=new Map(X.map(x=>[x,P.filter(p=>val(p,x)).length]));if([...c.values()].some(v=>!v))throw Error("cover");
 const n=new Map(X.map(x=>[x,Math.max(0,rr+1-c.get(x))]));
 const D=[...n.values()].reduce((a,b)=>a+b,0);
 const C=Q.map(p=>[p,X.filter(x=>n.get(x)>0&&n.get(x+p)>0&&E.every(h=>(h-x)%p!==0))]).filter(([p,L])=>L.length).sort((a,b)=>a[1].length-b[1].length);
 let B=[],calls=0;
 function f(i,L){
  calls++;if(C.length+L.length-i<=B.length)return;
  if(i===C.length){B=L.slice();return;}
  const [p,A]=C[i];for(const x of A)if(n.get(x)>0&&n.get(x+p)>0){
    n.set(x,n.get(x)-1);n.set(x+p,n.get(x+p)-1);L.push([p,x,x+p]);f(i+1,L);L.pop();n.set(x,n.get(x)+1);n.set(x+p,n.get(x+p)+1);
    if(B.length===C.length)return;
  }
  f(i+1,L);
 }
 f(0,[]);for(const [p,x,y] of B){n.set(x,n.get(x)-1);n.set(y,n.get(y)-1);}
 const used=new Set(B.map(z=>z[0])),A=B.map(([p,x])=>[p,x]);
 for(const p of Q)if(!used.has(p)){
   const x=X.find(x=>n.get(x)>0&&E.every(h=>(h-x)%p!==0));
   if(x===undefined)throw Error("singleton issue");
   n.set(x,n.get(x)-1);A.push([p,x]);
 }
 let p=170;
 for(const x of X)while(n.get(x)>0){for(p++;!isPrime(p);p++);A.push([p,x]);n.set(x,n.get(x)-1);}
 if(A.length!==D-B.length||X.some(x=>c.get(x)+A.filter(([p,i])=>(x-i)%p===0).length<rr+1))throw Error("witness");
 return [D,B.length,D-B.length,p,C.length,calls];
}
const starts=["74715654815580027375769095709218986909446513","105444218720505187697860336410884988326952133","180114633706432652547716264530048736325885553","276717310961387024036924669692583592489540343","115744111070402560080508270757486291531965543","12724429213776792441006990903968853504497989","111997613799998311847839283966516111006411179","180444671054195567915228830621119777839308189","80206504830072435444826675173419697824832919","20340123654558979846650894076738519887565453"];
const data=starts.map(x=>Array.from({length:5},(_,i)=>cost(BigInt(x),i+1).slice(2,4)));
const minima=Array.from({length:5},(_,i)=>Math.min(...data.map(r=>r[i][0])));
if(minima.join()!=="100,246,404,563,724")throw Error("minima");
const winners=Array.from({length:5},(_,i)=>data.flatMap((row,j)=>row[i][0]===minima[i]?[j]:[]));
if(JSON.stringify(winners)!=="[[0],[0],[0,1,4],[1,4],[1,4]]")throw Error("crossover");
if([0,1,2,3,4].map(i=>data[winners[i][0]][i][1]).join()!=="727,1777,3019,4337,5717")throw Error("caps");
```
