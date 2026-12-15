# The exact one-hole rewrite component at ceiling 149

The [radius-five census](https://github.com/eliottcassidy2000/math/blob/fc7b9b6f4cf9e8297ce678b10c238c526bb659e4/research/gilbreath-span-498-ceiling-149-holes-radius-five.md) leaves a path question: can longer single-residue rewrites move the one uncovered label while **never** leaving a second one? Yes for actual offset **212**, but no for **302** from the published starting assignment. The connected component has exactly **1,160 assignments** and **2,561 undirected edges**. Its nine hole locations are shown below. The component is not claimed to exhaust all optimal assignments.

Use the [published ceiling-151 assignment](https://github.com/eliottcassidy2000/math/blob/dbe27d6113a306cecaffebc2d84a7cd645b9753a/research/gilbreath-mod-seven-span-498-blocker-ceiling-151.md), delete 151, and retain only safe residues, so no marked label is hit. Vertices in this search are ceiling-149 assignments with one hole. An edge changes one prime's residue and keeps one hole. By the [exact ceiling certificate](https://github.com/eliottcassidy2000/math/blob/325e13eb8ae728d9b26f46172abe645a76da492e/research/gilbreath-mod-seven-span-498-exact-blocker-ceiling-151.md), these are all optimum covers. From the starting assignment, the shortest distances to a specified hole are:

| actual offset | 80 | 86 | 116 | 158 | 170 | 212 | 308 | 350 | 440 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| rewrites | 0 | 1 | 1 | 2 | 1 | 4 | 2 | 1 | 2 |

For offset 212, the four successive changes are `107:40, 101:58, 89:65, 137:79`, with the residues written in half-offset convention. The successive actual holes are 116, 308, 158, 212. The radius-five census's offset 302 lies outside this component: every path from this starting assignment to any such optimum must pass through at least two holes. This does not contradict the shorter Hamming-radius witness for offset 212, since the optimal path can use a different assignment at that offset.

## Why the enumeration closes

For a fixed prime's current residue, its **private sites** are the skipped labels covered by it and by no other current prime. Changing the residue uncovers every private site: distinct classes of one prime are disjoint. The new residue can fill at most one previously uncovered site, the current hole. Consequently:
* with at least two private sites, there is no legal move;
* with exactly one, the only candidate is the residue through the current hole, if it is safe;
* with no private sites, any different safe residue avoiding the hole is legal.

The breadth-first replay implements these exact rules with finite bitsets and ends only when the queue is exhausted. Every reached assignment actually has **no redundant guard**, so allowing deletion or insertion of a guard does not open a route within the one-hole set either. The maximum shortest distance from the starting assignment within the component is nine. No prime occurrence or assertion about optimal covers outside the component is made.

```js
const R=[[3,2],[5,2],[7,6],[11,4],[13,3],[17,12],[19,12],[23,6],[29,22],[31,11],[37,19],[41,33],[43,21],[47,10],[53,25],[59,49],[61,30],[67,28],[71,1],[73,32],[79,45],[83,2],[89,79],[97,26],[101,53],[103,60],[107,58],[109,99],[113,43],[127,48],[131,100],[137,106],[139,66],[149,61],[151,40]];
const O=[0,9,18,24,36,39,54,84,96,129,141,171,186,189,201,219,234,249];
const U=Array.from({length:250},(_,i)=>i).filter(i=>!O.includes(i));
const hit=(x,[p,a])=>x%p===a;
if(O.some(x=>R.some(w=>hit(x,w)))||U.some(x=>!R.some(w=>hit(x,w))))throw Error("coverage");
function oneHoleComponent(O,U,R){
 R=R.slice(0,-1);
 const full=(1n<<BigInt(U.length))-1n, idx=new Map(U.map((x,i)=>[1n<<BigInt(i),x]));
 const M=R.map(([p])=>Array.from({length:p},(_,a)=>O.some(x=>x%p===a)?null:U.reduce((m,x,i)=>m|(x%p===a?1n<<BigInt(i):0n),0n)));
 const orig=R.map(([p,a])=>a),key=z=>String.fromCharCode(...z);
 let states=[key(orig)],past=[-1],dist=[0],seen=new Set(states),holes=new Map(),maxRed=0,arc=0;let i=0;
 for(;i<states.length;i++){
  const s=states[i],a=Array.from(s,x=>x.charCodeAt(0)),v=a.map((r,j)=>M[j][r]);
  const P=[0n],S=Array(v.length+1).fill(0n);
  for(let j=0;j<v.length;j++)P.push(P[j]|v[j]);
  for(let j=v.length-1;j>=0;j--)S[j]=S[j+1]|v[j];
  const hole=full^P.at(-1),x=idx.get(hole);if(x===undefined)throw Error("not one hole");
  if(!holes.has(x))holes.set(x,i);
  let red=0;
  for(let j=0;j<v.length;j++){
   const privateSites=v[j]&~(P[j]|S[j+1]),p=R[j][0];
   let candidates=[];
   if(privateSites===0n){red++;candidates=M[j].flatMap((mask,b)=>mask!==null&&b!==a[j]&&!(mask&hole)?[b]:[]);}
   else if((privateSites&(privateSites-1n))===0n&&M[j][x%p]!==null)candidates=[x%p];
   for(const b of candidates){
    arc++;
    const t=s.slice(0,j)+String.fromCharCode(b)+s.slice(j+1);
    if(seen.has(t))continue;
    seen.add(t);states.push(t);past.push(i);dist.push(dist[i]+1);
   }
  }
  maxRed=Math.max(maxRed,red);
 }
 const w=[...holes].sort((a,b)=>a[0]-b[0]).map(([h,j])=>[h,dist[j],Array.from(states[j],(v,i)=>[R[i][0],v.charCodeAt(0)]).filter(([p,a],i)=>true)]);
 return {done:i===states.length,n:states.length,calls:i,arc,maxRed,holes:w.map(([a,b])=>[a,b]),maxDist:dist.reduce((a,b)=>Math.max(a,b),0)};
}
const out=oneHoleComponent(O,U,R);
const expect={done:true,n:1160,calls:1160,arc:5122,maxRed:0,holes:[[40,0],[43,1],[58,1],[79,2],[85,1],[106,4],[154,2],[175,1],[220,2]],maxDist:9};
if(JSON.stringify(out)!==JSON.stringify(expect))throw Error(JSON.stringify(out));
const base=R.slice(0,-1).map(x=>x.slice()), holes=[];
for(const [p,a] of [[107,40],[101,58],[89,65],[137,79]]) {
 base.find(r=>r[0]===p)[1]=a;
 if(O.some(x=>base.some(([q,b])=>x%q===b)))throw Error("mark hit");
 const h=U.filter(x=>base.every(([q,b])=>x%q!==b));if(h.length!==1)throw Error("not optimal");
 holes.push(h[0]);
}
if(holes.at(-1)!==106)throw Error("wrong final hole");
```
