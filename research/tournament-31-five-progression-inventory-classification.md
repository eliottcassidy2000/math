# All 378 minimal progression inventories in the named Steiner reserve

The [five-progression lower bound](https://github.com/eliottcassidy2000/math/blob/d62d0c923923cba4e9445eb8d2e1c451ea66c87c/research/tournament-31-noncyclic-progression-lower-mod31.md) leaves an exact, small list of orbit inventories to test physically. Every five-term multiset of repeated distances whose square charges sum to zero mod 31 gives **exactly one** feasible orbit inventory. There are 378: 15 supported on two progression orbits, 90 on three, 180 on four and 93 on five. All 15 legal orbit counts in these inventories lie between 6 and 13. In particular none may be deleted entirely in a minimum-progression placement search.

For each progression distance d include two copies of d and one of its undirected doubled distance in the column. Subtract the chosen five columns from the all-31 target. The legal columns form a square matrix A. The attached integer matrix K verifies AK=279I, so the remaining legal inventory is unique over Q and its integrality, nonnegativity and orbit capacities can be checked directly. The exhaustive search visits all five-term multisets of fifteen marks, discarding exactly those with nonzero charge. Each surviving inventory uses at most five entries from any progression orbit, well below its separate 15-triangle bound. These are inventory checks, not pair-disjoint placements.

```js
const L=[[1,9,10],[1,7,8],[1,3,4],[2,14,15],[2,11,13],[2,6,8],[3,9,12],[3,7,10],[4,12,15],[4,5,9],[5,12,14],[5,11,15],[6,11,14],[6,7,13],[8,10,13]], K=[[125,35,-79,-46,5,56,-34,-91,41,113,-13,38,-22,-43,8],[41,-22,-46,5,-43,-91,125,113,38,-79,56,8,-34,35,-13],[113,-13,125,41,38,35,-91,-22,-79,-34,-43,-46,56,8,5],[-13,41,35,-22,-34,-46,8,5,56,-43,-79,-91,38,125,113],[8,125,-43,35,-22,-79,38,-46,-13,5,113,56,41,-34,-91],[5,113,8,-13,56,125,-46,41,-43,38,-34,35,-79,-91,-22],[-34,-43,113,-79,-46,-13,-22,56,125,-91,8,41,35,5,38],[-79,56,41,38,8,-22,113,-34,-46,125,35,5,-91,-13,-43],[-22,5,-91,113,-79,8,35,-13,-34,56,38,125,-43,-46,41],[-91,8,-34,125,41,-43,56,35,113,-22,5,-79,-13,38,-46],[56,38,-22,-34,125,5,-13,-43,-91,35,-46,113,8,41,-79],[35,-46,56,-91,113,38,-43,8,-22,-13,41,-34,5,-79,125],[-43,-79,-13,56,-91,41,5,38,35,8,125,-22,-46,113,-34],[38,-34,5,-43,35,113,41,-79,8,-46,-91,-13,125,-22,56],[-46,-91,38,8,-13,-34,-79,125,5,41,-22,-43,113,56,35]];
const u=[0,1,4,14,16,5,25,28,2,10,20,18,7,9,19,8];
const d=x=>Math.min(x,31-x);
const A=Array.from({length:15},(_,i)=>L.map(S=>+S.includes(i+1)));
const dot=(x,y)=>x.reduce((s,t,i)=>s+t*y[i],0);
for(let i=0;i<15;i++)for(let j=0;j<15;j++)
 if(A[i].reduce((s,x,k)=>s+x*K[k][j],0)!==279*(i===j))throw Error("inverse");
const H=[0,0,0,0,0,0], cur=[];let lo=31,hi=0;
function visit(l,s){
 if(cur.length<5){for(let j=l;j<=15;j++){cur.push(j);visit(j,s+u[j]);cur.pop()}return;}
 if(s%31)return;
 const b=Array(15).fill(31);
 for(const j of cur){b[j-1]-=2;b[d(2*j)-1]--;}
 const x=K.map(r=>dot(r,b)/279);
 if(x.some(v=>!Number.isInteger(v)||v<0||v>31)||A.some((r,i)=>dot(r,x)!==b[i]))throw Error("bad inventory");
 H[new Set(cur).size]++;lo=Math.min(lo,...x);hi=Math.max(hi,...x);
}
visit(1,0);
if(String(H)!=="0,0,15,90,180,93"||lo!==6||hi!==13)throw Error("wrong count");
```

There is also a reusable arithmetic explanation for the inventory test: the denominators divide 279=9·31. Mod 9, each progression column multiplied by K is constant 6 across the fifteen coordinates, so the 3-adic check only asks for the total progression count to be 2 mod 3. Mod 31, these transformed progression columns are all proportional to the same vector, with coefficient equal to the square charge of their repeated distance. Thus both congruences constrain the particular right-hand side, not just the rank of A.
