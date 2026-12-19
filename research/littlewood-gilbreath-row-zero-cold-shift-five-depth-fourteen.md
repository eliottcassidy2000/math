# Shift five survives to first positive depth fourteen with row zero cold

Columns 0 and 5 start with half-gap 1. Both remain in {0,1} until a common first hot depth, counting row zero as part of the cold histories. For wheel-admissible words the following thresholds are exact:

| Depth | Minimum half-gap cap | Words at cap | Minimum span at that cap |
|---:|---:|---:|---:|
| 12 | 8 | 2 | 128 |
| 14 | 10 | 4 | 168 |

At depth 13 no wheel-admissible word has half-gap cap at most 40; that finite hole is not a cap-free exclusion.

A depth-12 witness is `1,2,3,3,6,1,2,3,4,3,2,4,5,4,5,7,8,1`, whose two apices are 2 and 3. The depth-14 witness is
```
1 2 3 3 6 1 2 3 4 6 3 2 7 3 2 10 8 7 5 6
```
Its tracked histories (starting in row zero) are
```
1 1 0 1 1 0 0 1 1 1 1 0 0 0 2
1 1 0 0 1 0 0 0 0 0 1 1 1 1 2
```
Thus even the first hot *height* matches at depth 14. The row-zero stops pass the full wheel for their lengths. By assigning a distinct prime larger than the span to each unwanted even offset, CRT forces those interlopers composite in one class without obstructing any required prime form. Infinite actual consecutive-prime realizations would follow from Dickson; none is asserted here. This moving-window test is separate from the fixed prime-2 wall.

## Exact replay

Use only the evolving right edge, as in the [shift-three cap comparison](./littlewood-gilbreath-shift-three-first-hot-cap-staircase.md). When the right edge ends at input index i, the observations at starts 0 and 5 occur at depths i and i−5. This means a rejected prefix can never become valid by adding inputs. The prime wheel test is also monotone on prefixes. The replay checks the lower cap, and counts every word at the stated minimum.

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
for(const [r,cap,n,s] of [[12,8,2,128],[14,10,4,168]]){
 if(scan(r,cap-1)[0]||scan(r,cap).join()!==[n,s].join())throw Error("minimum");
}
if(scan(13,40)[0])throw Error("depth thirteen");
```
