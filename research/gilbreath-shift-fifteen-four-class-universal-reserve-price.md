# One common reserve for four sharp shift-15 CRT classes

The [four-completion core](https://github.com/eliottcassidy2000/math/blob/ec393e8124c67f1a85855ed3fa434e9577d1cc9e/research/gilbreath-shift-fifteen-new-sharp-core-four-completions.md) has a new exact reserve price if the backup is required to work **without knowing which of its four base classes is used**. All four base classes remain available; assign the same residues to the extra primes in all four extensions. After any r≥1 odd-prime-bucket losses, the exact extra budget is:

| r | Extra primes | Minimum largest prime |
|---:|---:|---:|
|1|104|751|
|2|250|1801|
|3|407|3041|
|4|566|4357|
|5|727|5743|
|6|888|7177|

For every r≥4 the number is **161r−78**, and the cap is the last of that many primes after 109. The comparison target differs from the [ten-class frozen-cover optimization](https://github.com/eliottcassidy2000/math/blob/fc7821651bf97b6a16922106d5053ba59e2fd21f/research/heraclitus_gilbreath_shift15_ten_class_reserve_crossover.md), which chooses one base class before assigning its reserve.

The common-bank demand at site x is the positive part of r+1 minus the **minimum** original degree over the four classes. Taking this minimum is both necessary (adversary chooses the weakest class at that site) and sufficient (the added degree is the same in each class). Its histogram is 112,36,9,2,2 sites at degrees 1 through 5. Only the ten primes in (109,170) can cover two sites, and their labelled pair stock produces exactly eight disjoint useful double hits at r=1 and ten at every r≥2; the latter follows by retaining the r=2 capacitated choices as demand increases. Subtract those savings from the total demand. For every displayed r we can spend each unused small-prime label on one remaining legal site, then all the rest on prime labels above 170 in increasing order. Beyond r=4, reuse the double hits and assignments from r=4 and add a single new prime per site per added fault. The construction is an exact certificate budget, not an assertion of simultaneous prime endpoints.

```js
const starts=["276717310961387024036924669692583592489540343","115744111070402560080508270757486291531965543","180114633706432652547716264530048736325885553","105444218720505187697860336410884988326952133"],E=[0,15,32,54,77,92,125,140,155,170],X=Array.from({length:169},(_,j)=>j+1).filter(x=>!E.includes(x));
const prime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,k)=>k+2).every(d=>p%d);
const P=Array.from({length:107},(_,i)=>i+3).filter(prime),Q=Array.from({length:60},(_,i)=>i+110).filter(prime);
const D=starts.map(y=>X.map(x=>P.filter(p=>(BigInt(y)+2n*BigInt(x))%BigInt(p)===0n).length));
const d=X.map((x,i)=>Math.min(...D.map(row=>row[i])));
if([1,2,3,4,5].map(i=>d.filter(x=>x===i).length).join()!=='112,36,9,2,2')throw Error('bad minimum');
const legal=(p,x)=>E.every(y=>(x-y)%p);
function bank(r){
 const needs=new Map(X.map((x,i)=>[x,Math.max(0,r+1-d[i])])),total=[...needs.values()].reduce((s,x)=>s+x,0);
 const S=Q.map(p=>[p,X.filter(x=>needs.get(x)>0&&needs.get(x+p)>0&&legal(p,x))]).sort((a,b)=>a[1].length-b[1].length);
 let best=[];
 function go(i,path){if(path.length+S.length-i<=best.length)return;if(i===S.length){best=path.slice();return;}
  const [p,L]=S[i];
  for(const x of L)if(needs.get(x)>0&&needs.get(x+p)>0){
   needs.set(x,needs.get(x)-1);needs.set(x+p,needs.get(x+p)-1);path.push([p,x]);go(i+1,path);path.pop();
   needs.set(x,needs.get(x)+1);needs.set(x+p,needs.get(x+p)+1);
   if(best.length===S.length)return;
  }go(i+1,path);
 }
 go(0,[]);
 for(const [p,x] of best){needs.set(x,needs.get(x)-1);needs.set(x+p,needs.get(x+p)-1);}
 const pairs=best.length,A=best.slice();
 for(const p of Q.filter(p=>!A.some(y=>y[0]===p))){
  const x=X.find(x=>needs.get(x)>0&&legal(p,x));
  if(x===undefined)throw Error('singleton unavailable');
  needs.set(x,needs.get(x)-1);A.push([p,x]);
 }
 let p=170;
 for(const x of X)while(needs.get(x)>0){while(!prime(++p)){}A.push([p,x]);needs.set(x,needs.get(x)-1);}
 if(A.length!==total-pairs||new Set(A.map(a=>a[0])).size!==A.length||!A.every(([p,x])=>legal(p,x))||
  X.some((x,i)=>d[i]+A.filter(([p,y])=>(x-y)%p===0).length<r+1))throw Error('coverage or count');
 return [total,pairs,A.length,p];
}
const A=[[1,104,751],[2,250,1801],[3,407,3041],[4,566,4357],[5,727,5743],[6,888,7177]];
for(const [r,a,p] of A){const [D,B,b,q]=bank(r);if(b!==a||q!==p||B!==(r===1?8:10))throw Error('common bank');}
```
