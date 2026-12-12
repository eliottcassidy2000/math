# Three orbit packets repair the symmetric Hoffman–Singleton hole

This is a separate operation from [adding slack to the marked rows](https://github.com/eliottcassidy2000/math/commit/b3b744883336e654260069efbe1c428c6fa5fb1f): the input addition here must itself be a **nonnegative triangle packet** and is allowed to activate new rows. For [Gauss's symmetric 25-unit demand](https://github.com/eliottcassidy2000/math/blob/378872929cbfea4c87317d28878211222b9c95f0/05-knowledge/results/gauss_hoffman_singleton_positive_triangle_hole_and_one_layer_repair_20261212.md), the minimum size when **both the packet and the resulting integral filling are rotation-invariant** is exactly **15 triangles**, i.e. three triangle orbits. The unrestricted minimum is between three and fifteen. None of these statements restricts merely the demand to be invariant while allowing a noninvariant packet or filling.

With Gauss's numbering, add triangle orbits **136, 42, 303** and fill using **139, 2, 304, 40, 54, 166, 186, 337**. Each orbit has five triangles. The certificate is equality of row sums on the 105 orbit rows. Each orbit of triangles contributes one unit per row in each of its three distinct chart orbits, so it lifts without change of multiplicity. The packet uses 15 triangles instead of the full 175-triangle uniform layer. As \(2z\) has the original face filling, this packet also repairs every odd multiple of \(z\).

## Exact lower tests using only off-face branches

For an added packet, determine exactly which formerly zero rows now have positive demand. Group every off-face triangle by its first off-face row; the only admissible ones are in those groups and have all their off-face rows activated. Enumerate fillings of the activated rows using such triangles, rejecting overshoots on the original rows. Every branch strictly decreases the total remaining demand outside the face.

Once the outside is filled, solve the original face equations \(x_v+x_w=d_{vw}\). They are indexed by edges of a connected nonbipartite graph on the face triangles (in the quotient this graph can have multiple edges). Along a rooted spanning tree the weights are uniquely expressed as \(\pm t+u_v\), with integral offsets. Every non-tree edge either verifies a consistency condition or fixes \(t\) in \(\frac12\mathbb Z\). The odd cycle makes this unique; check nonnegative integrality. Thus the refusal certificates need no integer branching inside the face.

In the quotient, audit each of 350 one-orbit choices and all 61,425 unordered pairs with repetition. None works. In the full chart, Gauss already ruled out one triangle. To rule out two, rotate the first triangle to the representative of its orbit and try all 1,750 second triangles. None of the 612,500 trials works. Three is not asserted optimal in the unrestricted case.

## Replay

Append to Gauss's first replay, with its Q, trips, and z:

```js

function checkRepairs(x,y){

const {trips}=x,{base,orbits}=y;
const face=[],outside=Array.from({length:base.length},()=>[]);
const off=trips.map((t,i)=>{const r=t.filter(x=>!base[x]);if(!r.length)face.push(i);else outside[r[0]].push(i);return r});
const active=base.flatMap((d,i)=>d?[i]:[]);
const td=Array.from({length:base.length},()=>[]);
face.forEach((j,s)=>trips[j].forEach(a=>td[a].push(s)));
const adj=face.map(j=>trips[j].map(a=>[td[a][0]===face.indexOf(j)?td[a][1]:td[a][0],a]));
const order=[0],seen=new Set(order),parent=Array(face.length);
for(const i of order)for(const [j,a] of adj[i])if(!seen.has(j)){seen.add(j);order.push(j);parent[j]=[i,a];}
const dem=Int8Array.from(base),sgn=new Int8Array(face.length),u=new Int8Array(face.length);sgn[0]=1;
for(const j of order.slice(1))sgn[j]=-sgn[parent[j][0]];
function complete(){
 u[0]=0;for(const j of order.slice(1)){const [i,a]=parent[j];u[j]=dem[a]-u[i];}
 let t=null;
 for(const a of active){const [i,j]=td[a], s=sgn[i]+sgn[j], r=dem[a]-u[i]-u[j];if(!s){if(r)return null;}else if(t===null)t=r/s;else if(r!==s*t)return null;}
 if(t===null||!Number.isInteger(t))return null;
 const vals=face.map((_,i)=>u[i]+sgn[i]*t);
 return vals.some(v=>v<0)?null:face.flatMap((j,i)=>Array(vals[i]).fill(j));
}
function solve(add){
 for(const j of add)for(const a of trips[j])dem[a]++;
 const extra=[...new Set(add.flatMap(j=>off[j]))];
 const cols=[];for(const v of extra)for(const c of outside[v])if(off[c].every(a=>dem[a]))cols.push(c);
 let ans=null;
 {
  const inc=extra.map(a=>cols.filter(c=>off[c].includes(a)));
  const out=[];
  function go(){
   const v=extra.findIndex(a=>dem[a]);if(v<0){
    const fill=complete();if(fill){ans=[...out,...fill];return true}return false;
   }
   for(const c of inc[v])if(trips[c].every(b=>dem[b])){
    out.push(c);for(const a of trips[c])dem[a]--;
    const b=go();for(const a of trips[c])dem[a]++;
    if(b)return true;out.pop();
   }return false;
  }
  go();
 }
 for(const j of add)for(const a of trips[j])dem[a]--;
 return ans;
}

const count=trips.length===1750?orbits.length:trips.length;
if(trips.length===1750){
 for(const [i] of orbits)for(let j=0;j<trips.length;j++)
  if(solve([i,j]))throw Error("two-triangle repair");
}else{
 for(let i=0;i<trips.length;i++){
  if(solve([i]))throw Error("one-orbit repair");
  for(let j=i;j<trips.length;j++)if(solve([i,j]))throw Error("two-orbit repair");
 }
 const add=[136,42,303], out=[139,2,304,40,54,166,186,337];
 const t=base.slice();for(const j of add)for(const a of trips[j])t[a]++;
 for(const j of out)for(const a of trips[j])t[a]--;
 if(!solve(add)||t.some(Boolean))throw Error("three-orbit witness");
}
}
checkRepairs({trips:Q.E.map(e=>e[0])},{base:Q.vv.map(o=>z[o[0]]),orbits:[]});
// Slower, but exhaustive at the two-triangle boundary:
checkRepairs({trips},{base:Array.from(z),orbits:Q.E.map(e=>e[1])});

```
