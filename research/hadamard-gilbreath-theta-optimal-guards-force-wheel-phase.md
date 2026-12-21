# Optimal theta guards force the common wheel phase

The [four-guard additive lift](https://github.com/eliottcassidy2000/math/blob/d82b2b9d3871898a9426d3eb6f4c1157496ee3f0/research/hadamard-gilbreath-prime-theta-four-guards-phase-repair.md) for the six-tape prime theta was constructed with a common root-wheel phase 271 mod 2310. Even if the wheel phase may float separately at each cell, **four guards and an additive phase chart force all six cells back to 271**. This is a rigidity of composite-guard certificates, not an obstruction to individual mixed-phase prime blocks.

Allow each cell its own local guard menu first, an upper relaxation of sharing the same global four primes. After discarding wheel phases in which a selected site is obstructed, the phases admitting at most four additional guards are precisely
```
{271,1951}  {271,481,691}  {271,1951}
{271,1531}  {271,1471}     {271,691}.
```
In the bottom middle cell all listed phases need at least four guards. To establish the lists, for each wheel phase retain the unguarded unwanted sites. An additional prime may strike any one residue class provided no selected location is struck. For p≥41 it strikes at most one point: all offsets are even and within 78, so any collision requires p≤39. Such a prime can always strike any single unwanted site safely. Every phase has at least five unwanted sites. Consequently a four-guard solution must use at least one prime below 41, and the three singleton representatives 41,43,47 suffice to test all larger primes distinct from the smaller ones.

For additivity, intersect the three sets of possible top-minus-bottom differences; the intersection is {0}. At difference zero the top and bottom lists in each column intersect only at 271. The earlier guard construction attains that chart. The single-cell lower bound also means that floating phases cannot lower the guard count to three, even before additivity is imposed. Thus the two-cell residue repairs that keep either of the new wider-phase roots cannot retain optimal guard cost.

Exact replay:
```js
const W=2310,P=[2,3,5,7,11],Q=[13,17,19,23,29,31,37,41,43,47],
 U=["3263453436","3263615436","3263435436","5423453436","5423615436","5423435436"],
 Z=Array.from({length:79},(_,i)=>i);
const G=U.map(w=>{
 let A=[0];for(const c of w)A.push(A.at(-1)+2*+c);let out=[];
 for(let r=0;r<W;r++)if(A.every(x=>P.every(p=>(x+r)%p))){
  let h=Z.filter(x=>!A.includes(x)&&P.every(p=>(x+r)%p));
  if(h.length<5)throw Error("singleton reduction");
  let dp=new Map([[0,0]]);
  for(const p of Q){
   const S=h.filter(x=>A.every(y=>(x-y)%p!==0)).map(x=>h.reduce((s,y,j)=>s|(+((x-y)%p===0)<<j),0));
   let F=new Map(dp);for(const [v,k] of dp)if(k<4)for(const s of S)F.set(v|s,Math.min(F.get(v|s)??5,k+1));dp=F;
  }
  const k=dp.get((1<<h.length)-1)??5;
  if(k<=4)out.push([r,k]);
 }return out;
});
if(JSON.stringify(G)!=="[[[271,4],[1951,3]],[[271,3],[481,4],[691,4]],[[271,3],[1951,4]],[[271,4],[1531,4]],[[271,4],[1471,4]],[[271,4],[691,4]]]")throw Error("guard chart");
for(let d=0;d<W;d++){
 let C=[0,1,2].map(i=>G[i+3].map(x=>x[0]).filter(y=>G[i].some(([x])=>(x-y+W)%W===d)));
 if(C.every(x=>x.length)&&(d!==0||JSON.stringify(C)!=="[[271],[271],[271]]"))throw Error("unexpected additive chart");
}
```
