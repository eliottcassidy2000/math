# A hexagonal band needs 12 adaptive interval reads against two lies

The [polygon interval-parity model](https://github.com/eliottcassidy2000/math/blob/e4457d55628f9e3d1b4cf3b907ad7b55885cb77b/research/polygon-interval-parity-exact-fault-budget.md) has fixed optimum 15 at the first feasible size for two lies, the hexagon. Its **adaptive optimum is 12**, by exact decision-state recursion. There are 15 distinct reads, one per chord, and 15 nonzero response supports, one per two breaks. This is the same minimum-size transition as triangle versus pentagon at one lie, but adaptivity now saves three relative to the complete fixed stock.

A state is the set Q of queried chords and its positive answers Y. A constant band remains viable iff |Y|≤2. A cut with support B remains viable iff |(B∩Q)△Y|≤2. Once either hypothesis disappears the state is terminal. If both stay alive but a cut’s remaining distance is no more than the sum of its remaining lie budget and the zero word’s remaining lie budget, even reading all remaining chords cannot distinguish this pair. Otherwise try each fresh chord and require both answers to win with one fewer read left. A chord disjoint from every viable target support gives the same true answer under all live hypotheses; it cannot improve a worst-case decision tree, so skipping it is safe. This recurrence proves the lower and upper bounds together without assuming symmetry of the decision tree.

```js
function find(n,t){
const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
const all=(1<<E.length)-1,B=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let w=0;for(let z=0;z<E.length;z++){const [a,b]=E[z];if((i<=a&&a<j)!==(i<=b&&b<j))w|=1<<z;}B.push(w);}
const pop=x=>{let r=0;for(;x;x&=x-1)r++;return r;}, M=new Map();
function F(Q,Y,h){
 const m=pop(Y);if(m>t)return true;
 let L=B.filter(b=>pop((b&Q)^Y)<=t);if(!L.length)return true;if(!h)return false;
 if(L.some(b=>pop(b&~Q)<=2*t-m-pop((b&Q)^Y)))return false;
 const key=Q*(1<<E.length)+Y;const prev=M.get(key);if(prev!==undefined&&(prev[0]===h||prev[0]<=h&&prev[1]||prev[0]>=h&&!prev[1]))return prev[1];
 let C=E.map((_,i)=>i).filter(i=>!(Q>>i&1)).map(i=>[i,L.filter(b=>b>>i&1).length]).filter(x=>x[1]).sort((a,b)=>b[1]-a[1]);
 for(const [i] of C){const r=1<<i; if(F(Q|r,Y,h-1)&&F(Q|r,Y|r,h-1)){M.set(key,[h,true]);return true;}}
 M.set(key,[h,false]);return false;
}
const out=[];for(let h=0;h<=E.length;h++){let f=F(0,0,h);out.push([h,f,M.size]);if(f)break;}return out;
}
const q=find(6,2);
if(q.length!==13||q[11][1]||!q[12][1])throw Error('hexagon budget');
```
