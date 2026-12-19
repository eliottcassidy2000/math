# A shift-five common first hit at depth sixteen

Counting row zero, columns 0 and 5 remain binary for sixteen rows of this admissible half-gap word and then both reach 2:
```
1 2 3 3 6 1 2 3 4 5 6 7 8 7 6 6 3 5 6 7 8 1
```
The span is 200, the minimum possible half-gap cap at depth sixteen is 8, and this word is unique at that cap. Its offsets leave 1,1,1,1,1,2,2,3,5 residues unused at 2,3,5,7,11,13,17,19,23 respectively; larger primes cannot obstruct 23 marked sites. This is a wheel result, not a consecutive-prime realization. Using the [same right-edge replay as at depths twelve and fourteen](./littlewood-gilbreath-row-zero-cold-shift-five-depth-fourteen.md), the sharp half-gap caps at depths 12,14,16 are respectively 8,10,8.

```js
function scan(r, cap){
 const L=r+6, P=[3,5,7,11,13,17,19,23].filter(p=>p<=L+1);
 let count=0, shortest=Infinity;
 function go(i,prev,span,masks){
   if(i===L){count++;shortest=Math.min(shortest,span);return}
   for(let x=1;x<=cap;x++){
     if((i===0||i===5)&&x!==1)continue;
     const a=span+2*x,m=P.map((p,j)=>masks[j]|(1<<(a%p)));
     if(m.some((v,j)=>v===(1<<P[j])-1))continue;
     const e=[x];
     for(let t=1;t<=i;t++)e[t]=Math.abs(e[t-1]-prev[t-1]);
     if(i<=r&&(i===r?e[i]<2:e[i]>1))continue;
     if(i>=5&&(i===r+5?e[i-5]<2:e[i-5]>1))continue;
     go(i+1,e,a,m);
   }
 }
 go(0,[],0,P.map(()=>1));
 return [count,shortest];
}
if(scan(16,7)[0] || scan(16,8).join()!=="1,200")throw Error("depth sixteen");
```
