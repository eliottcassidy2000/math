# Two difference-width intervals repair one erasure at the palindromic cutoff

At the [palindromic cutoff](https://github.com/eliottcassidy2000/math/blob/e1506dd325c520ede9d12f18705f45ed9af438c2/research/gilbreath-two-width-palindromic-prefix-cutoff-27-127.md), take coprime 3≤u<v and N=u+v−3 cells. Query all intervals of widths u and v. Exactly **two additional queries** are needed to recover the full row after any one erased report. Both can have width v−u: their prefix endpoints are (u−2,v−2) and (u−1,v−1). In fact for v≥u+2, two are necessary even if the goal is only *all palindromic targets*. For v=u+1 one extra query suffices for palindromic targets only. The distinction from [one wrong response in the longer consecutive-width setting](https://github.com/eliottcassidy2000/math/blob/8f8b2dadc3b9e7112dbfa7b8d1d6ae679411296b/research/gilbreath-two-width-pools-one-error-optimal-third-width.md) matters: an erasure is marked, not an unknown error.

## Proof

The initial prefix graph has exactly two components. Identify each width-u path to a residue; the width-v edges form the coprime cycle with the edges at starts u−2 and u−1 removed. Each component in the original graph is a tree. For v≥u+2, direct inspection of the incident edges shows maximum degree two, with the four leaves u−2, u−1, v−2, v−1 (all other vertices have degree two). Reflection fixes both components setwise and pairs u−2 with v−1 and u−1 with v−2. Thus the components are two paths with these respective endpoints. The proposed two additional queries cross-pair their leaves, turning the whole graph into a cycle. Any one erasure leaves a connected graph, hence the full row is recoverable by differences of prefix sums. For necessity, each leaf must receive an additional incident query: if not, erasing its only query makes a palindromic target with opposite prefix charges at that leaf and its reflected mate unreadable. One query covers at most two leaves.

When v=u+1, the two components are a path from u−2 to u, and the isolated address u−1 fixed by reflection. The proposed two width-one queries join the isolated address to both path ends and again form a cycle. Full recovery needs at least two queries incident to the previously isolated vertex. For palindromic targets, the isolated vertex always has zero prefix charge, so a single width-two query between the path ends closes the only component that matters. At least one is needed because its two reflected leaves are distinct.

For (u,v)=(27,127), the four leaves are 25,26,125,126; the extra two reports both have width 100. This restores **all 151 entries** after one erasure, whereas without the extra reports only the palindromic target family is guaranteed. This is a fault-tolerant read interface, not a proof of Gilbreath.

```js
function gcd(a,b){return b?gcd(b,a%b):a;}
function components(N,E,skip){
 const p=Array.from({length:N+1},(_,j)=>j),f=x=>p[x]===x?x:p[x]=f(p[x]);
 E.forEach(([a,b],j)=>{if(j!==skip)p[f(a)]=f(b);});
 return p.map((_,j)=>f(j));
}
for(let u=3;u<=25;u++)for(let v=u+1;v<=45;v++){
 if(gcd(u,v)!==1)continue;
 const N=u+v-3,E=[];
 for(const w of[u,v])for(let j=0;j+w<=N;j++)E.push([j,j+w]);
 const more=[[u-2,v-2],[u-1,v-1]];
 const F=[...E,...more];
 if(new Set(F.map(a=>a.join(','))).size!==F.length)throw Error('duplicate');
 for(let k=0;k<F.length;k++)if(new Set(components(N,F,k)).size!==1)throw Error([u,v,k]);
 if(v===u+1){
  const G=[...E,[u-2,u]];
  for(let k=0;k<G.length;k++){const p=components(N,G,k);if(p.some((x,j)=>x!==p[N-j]))throw Error('mirror');}
 }
}

```
