# Nineteen is sharp for fixed partitions of the checkpoint decoder

In the [three-cell checkpoint decoder](https://github.com/eliottcassidy2000/math/blob/f1eea605a07f8db81b82222193204bc3b6319fae/research/collatz-narrow-crop-checkpointed-one-lie-threshold-search.md), there are 2,048 ordered candidates (1,024 scales). Take the specific strategy class that uses ordinary balanced search, divides its eleven search levels into fixed positive blocks, confirms both changed boundaries in lower-then-upper order, and rolls back one block on the first failed confirmation. Reject schedules that consume any threshold more than three times on any legal transcript.

Within this class the exact minimum worst-case number of physical reads is **19**. Of the 1,024 compositions of eleven, **17** attain it, including (5,4,2). Thus moving fixed block lengths alone cannot improve the displayed upper bound. The result is not a lower bound for general one-lie threshold strategies: branching on which boundary changed, using unbalanced search, or tracking compatible intervals instead of rolling back may still help. All schedules use the same stock of literal three-copy cells as the cited construction.

The replay checks every candidate order and possible one-lie position. It stops a schedule's replay as soon as there is an illegal fourth copy, a wrong answer, or a depth over the current incumbent. There is no need to test faults after depth 19 to decide whether a schedule attains depth 19 or better.

```js
const N=2048,L=11;
function run(z,lie,blocks){
 let q=0,lo=0,hi=N-1;const used=new Map();
 function read(k){let c=(used.get(k)||0)+1;used.set(k,c);if(c>3)return null;return (z<k)!=(++q===lie);}
 function one(){const k=(lo+hi+1)>>1,v=read(k);if(v===null)return false;if(v)hi=k-1;else lo=k;return true;}
 for(let i=0;lo<hi;i++){
  const a=lo,b=hi,c=blocks[i];if(!c)return 99;
  for(let j=0;j<c&&lo<hi;j++)if(!one())return 99;
  const v=lo>a?read(lo):false;if(v===null)return 99;
  const w=!v&&hi<b?read(hi+1):true;if(w===null)return 99;
  if(v||!w){lo=a;hi=b;while(lo<hi)if(!one())return 99;break;}
 }
 return lo===z?q:99;
}
function comps(n){if(!n)return [[]];return Array.from({length:n},(_,i)=>comps(n-i-1).map(x=>[i+1,...x])).flat();}
let best=20, winners=[];
for(const B of comps(L)){
 let worst=0;
 outer:for(let z=0;z<N;z++)for(let e=0;e<=22;e++){
  worst=Math.max(worst,run(z,e,B));if(worst>best)break outer;
 }
 if(worst<=best){if(worst<best)winners=[];best=worst;winners.push(B);}
}
if(best!==19||winners.length!==17||!winners.some(b=>b.join()==="5,4,2"))throw Error("checkpoint frontier");
```
