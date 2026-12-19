# Eight adaptive singleton-history reads in chronological order

[Earlier certificate and setup](https://github.com/eliottcassidy2000/math/blob/62f9a0214111aa93381f27477da761eb707f0ab4/research/euler-elementary-singleton-census-exact-read-budgets.md).

The optimum remains eight when ticks must be nondecreasing (several cells per tick allowed). The first read can be position −1 at tick 1, splitting the 143 histories 73 versus 70. Seven bits cannot reach 143 distinct transcripts. Append this exhaustive checker to the earlier replay. Column deduplication scans in tick order, so every retained column is an earliest representative of its read or complement.

```js
const ticks=where.map(p=>1+Math.floor(p/9));
function chronological(S,d,t){
 if(S.length<=1)return true;
 if(S.length>2**d)return false;
 const C=[];
 for(let k=0;k<24;k++){
  if(ticks[k]<t)continue;
  const a=[],b=[];
  for(const x of S)(x>>k&1?a:b).push(x);
  if(Math.max(a.length,b.length)<=2**(d-1))C.push([a,b,k]);
 }
 C.sort((x,y)=>Math.abs(x[0].length-x[1].length)-Math.abs(y[0].length-y[1].length));
 return C.some(([a,b,k])=>chronological(a,d-1,ticks[k])&&chronological(b,d-1,ticks[k]));
}
if(!chronological(words,8,1))throw Error("chronological depth");
```
