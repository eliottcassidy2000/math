# The entire 248-gap staggered guard needs just one exact 0/4 mark

**Finite exact result.** On the [three-plateau 143-cell guard](https://github.com/eliottcassidy2000/math/blob/da58da3083c887ec1db6e246787c15f4b3e8a617/research/gilbreath_two_sided_cap_guard_exact_plateau_budget_20261215.md), keep the supplied depth-172 heights other than 0 and 4 exact. Let every supplied 0/4 height vary independently, keeping its residue. Among fixed choices of 0/4 heights to certify, **exactly one is needed, and the only possible one is +98**. It must be 4. In particular **the entire 129-cell main guard needs none**. This sharpens the [13-mark sufficient certificate](https://github.com/eliottcassidy2000/each-problem/blob/971a504dbd5ff7f9a1aab3cc209507b48bb026aa/gilbreath/248-gap-satellite-exact-one-mark-and-fifteen-mark-screen.md) from Parmenides. The two satellite drops were already solved jointly in that source and by Euclid. The extra step here is exact shared-input gluing on all main cells, not an independent range computation.

Depth zero for the guard means physical depth 172. Set g=63 on offsets 0…65, 3 on 96…97, 4 on 104…108, and 0 elsewhere. A positive-depth guard cell (j,d) has g(j)≤d≤max(g(j),g(j−1)). No more than 63 source steps are needed, so the interval of raw ending offsets −63…109 contains all sources. With the supplied non-0/4 heights and the assumed shallow baseline, this checks every required positive-depth guard cell and thus pays every return to the shallow guard. It does **not** certify the supplied non-0/4 data or the prior/broader prime baseline.

## Exact compact certificate

Use an ordered binary decision diagram with terminal integer heights. Each variable is one physical 0/4 site; the low child is its actual height, the high child its flip. Two parent cells may depend on the same variable. To form the absolute difference, branch on the first variable occurring in either parent and restrict **both** parents on the same branch. Suppress a node with equal children, and reuse every repeated node and every repeated pair of input diagrams. This represents the exact common assignment by induction, unlike taking the Cartesian product of separate parent ranges. Equal diagrams give difference zero, without reading any site.

The complete re-sieved strip requires just 384 canonical diagram nodes. In the main guard, the terminal sets occur as follows: 62 cells are identically 0, 57 identically 2, 2 identically 4, and 8 take values in {0,4} with both possible. In the whole guard only (98,1) and (98,2) can exceed 4. Each is exactly 6 minus the height at +98, as [Parmenides](https://github.com/eliottcassidy2000/each-problem/blob/971a504dbd5ff7f9a1aab3cc209507b48bb026aa/gilbreath/248-gap-satellite-exact-one-mark-and-fifteen-mark-screen.md) identified for the late descent. Flipping just +98 with every other site held actual provides the lower bound for every fixed bank omitting that site. This is not a lower bound for arbitrary numeric observers, or for a different geometric guard.

The [independent finite reset](https://github.com/eliottcassidy2000/math/blob/cd504cf0916937946d54c60a4113a17377f2a162/research/gilbreath-248-edge-synchronization.md) and [cold quotient](https://github.com/eliottcassidy2000/math/blob/d715f660d70ec15dc2301e66147f28c7ccf1ec94/research/gilbreath_248_gap_cold_extension_reset_exact_20261215.md) explain *why* a group of nearby cuts can forget hidden bits. The diagram certificate instead evaluates all initial starts and changing cutoffs together, including those crossing the main and late boundaries. The [guard alternative](https://github.com/eliottcassidy2000/math/blob/4dd0e6f565f0a4cc51adb76466104dfec72d3a43/research/gilbreath_248_satellite_exact_guard_cost_without_height_mark.md) pays one more geometric cell to avoid the exact +98 read, a separate optimization.

```js
const lo=-63, hi=109;
function primes(a,b){
 const c=new Uint8Array(b-a+1);
 for(let p=2;p*p<=b;p++){
  let q=2;while(q*q<=p&&p%q)q++;
  if(q*q<=p)continue;
  for(let s=Math.max(p*p,Math.ceil(a/p)*p);s<=b;s+=p)c[s-a]=1;
 }
 return Array.from(c.keys()).filter(i=>!c[i]).map(i=>a+i);
}
const p=primes(191900000,191925000), k=p.indexOf(191913031);
if(p[k-1]!==191912783)throw Error("anchor");
let r=p;for(let t=0;t<172;t++)r=r.slice(1).map((v,i)=>Math.abs(v-r[i]));
const Y=r.slice(k+lo-172,k+hi+1-172), N=Y.length;
if(N!==173||Y[98-lo]!==4||p[k+98]!==191914561)throw Error("strip");
const nodes=[], table=new Map(), pairs=new Map();
function terminal(x){
 const key="v"+x;
 if(!table.has(key)){table.set(key,nodes.length);nodes.push([N,x,x]);}
 return table.get(key);
}
function branch(i,a,b){
 if(a===b)return a;
 const key=[i,a,b].join();
 if(!table.has(key)){table.set(key,nodes.length);nodes.push([i,a,b]);}
 return table.get(key);
}
function diff(a,b){
 if(a===b)return terminal(0);
 if(a>b)[a,b]=[b,a];
 const key=a+","+b;if(pairs.has(key))return pairs.get(key);
 const [i,x,y]=nodes[a],[j,z,w]=nodes[b];
 const q=i===N&&j===N?terminal(Math.abs(x-z)):
   i<j?branch(i,diff(x,b),diff(y,b)):
   i>j?branch(j,diff(a,z),diff(a,w)):
       branch(i,diff(x,z),diff(y,w));
 pairs.set(key,q);return q;
}
const g=j=>j>=0&&j<=65?63:j>=96&&j<=97?3:j>=104&&j<=108?4:0;
const target=[], main={};
let E=Y.map((x,i)=>x===0||x===4?branch(i,terminal(x),terminal(4-x)):terminal(x));
for(let d=1;d<=63;d++){
 const Q=[];for(let i=d;i<N;i++)Q[i]=diff(E[i-1],E[i]);E=Q;
 for(let j=0;j<=hi;j++)if(d>=g(j)&&d<=Math.max(g(j),g(j-1)))target.push([j,d,E[j-lo]]);
}
const bad=[], first=terminal(2), last=terminal(6);
for(const [j,d,id] of target){
 const S=[id], seen=new Set, V=new Set;
 for(const a of S){
  if(seen.has(a))continue;seen.add(a);
  const [i,l,h]=nodes[a];
  if(i===N)V.add(l);else S.push(l,h);
 }
 if(j<=66){const key=[...V].sort((a,b)=>a-b).join();main[key]=(main[key]||0)+1;}
 if([...V].some(v=>v>4)){
  bad.push([j,d]);
  if(String(nodes[id])!==String([98-lo,first,last]))throw Error("height law");
 }
}
if(String(bad)!=="98,1,98,2"||target.length!==143||nodes.length!==384||
 main["0"]!==62||main["2"]!==57||main["4"]!==2||main["0,4"]!==8)throw Error("certificate");
```
