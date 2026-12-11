# The next four diamond shells, and a finite core for every fixed sparse band

This extends [Hadamard's first three diamond shells](https://github.com/eliottcassidy2000/math/commit/ffbfcd29077266a9a743a99f92daed4715b08a7a). For every n>=16 the fourth through seventh positive diamond counts and their exact free-switch edit distances are:

| diamond count | distance | nontrivial source-normalized cores |
|---:|---:|---|
| 3n-15 | 1 | one five-vertex core, three cyclic triangles with a common edge |
| 3n-13 | 2 | one five-vertex core, three cyclic triangles whose overlap graph is a path |
| 3n-11 | 2 | the strongly connected four-vertex core and one directed triangle |
| 3n-9 | 3 | three disjoint directed triangles |

The statement describes the band through 3n-9 and does not identify the Chan-Pak Hamiltonian count set. Switching is free; the distance counts subsequent individual arc reversals needed to become switch-equivalent to transitive.

## A small root certifies the entire band

A diamond is a four-vertex tournament with a dominating or dominated cyclic triangle, invariant under cuts. Every five-set has an even number of diamonds. For a fixed anchor a, source-normalize at a by reversing the cut of its inneighbors, and let T be the family of cyclic triangles on the other n-1 vertices. The whole diamond support is the binary sum of the four-set stars on those triples: for a four-set not containing a, its diamond bit is the parity of the four triangles joined to a, by the five-card rule. For a four-set containing a this is true by definition.

Choose the anchor incident to the fewest diamonds. If their total is D, then k=|T|<=floor(4D/n). Each star has size n-3; any two distinct stars meet in at most one four-set. At a point with multiplicity m the odd indicator is at least m-2 binom(m,2). Summing yields

    D >= k(n-3)-2 binom(k,2) = k(n-k-2).

When D<=3n-9 and n>=17, a k>=4 would lie between 4 and 11; concavity in k makes the lower bound minimal at one of the two ends, and both exceed 3n-9. For n=16 the upper limit is nine, and both ends 4 and 9 still exceed 39. Hence k<=3. The k=1 or 2 supports give only the first three known counts. At k=3, no four-set contains all three of the cyclic triangles (a four-vertex tournament has at most two). Consequently

    D = 3(n-3)-2 e,

where e counts pairs of cyclic triangles that share an edge. This leaves precisely the four displayed counts once their cores are realized.

More generally, for a fixed k>=2, if n>=max(k^2+k+4,6k), every diamond support of weight <=k(n-3) has an anchor incident to at most k diamonds. The alternative anchor size u would be in [k+1,4k-1], and the same concave bound u(n-u-2) at both ends gives a contradiction. Thus every fixed sparse linear band reduces to tournaments with at most k cyclic triangles after one actual source normalization.

## The small cores and repairs

In a strongly connected tournament on s>=3 vertices, the increasing score sequence has proper partial sums at least binom(j,2)+1: the j vertices have at least one outgoing edge to the complement. Compared to the transitive score sequence, this is the partial-sum envelope from moving one unit from the largest score to the smallest. By convexity of binom(score,2), the number of cyclic triangles is at least s-2. One way to see the count is that the transitive triangle count is sum binom(score,2); the extremal envelope for a strong tournament decreases that upper bound by s-2. Thus if there are at most k cyclic triangles each nontrivial strong component has size at most k+2, and there are at most 3k vertices on cyclic triangles in all. The usual ordinal strong-component decomposition puts every cyclic triangle within one component.

For exactly three cyclic triangles the possibilities are three size-three components, a size-three plus a size-four component, or a single size-five component. On five vertices the two possibilities with exactly three cyclic triangles have either a common edge or form a path under edge overlap. The tiny exact check below counts 120 labelled strongly connected tournaments of each kind. Both are exhibited by reversing respectively one longest edge, or two suitable edges sharing the extreme vertex, in a transitive order. In the path case no one edge meets all three cycles, so two are necessary. The unique strongly connected four-vertex type has exactly two cyclic triangles and repairs by one shared edge. The ordinal sum adds the feedback arc counts of its nontrivial components. Thus the usual feedback arc numbers of the four normalized cores are 1,2,2,3.

Those lower bounds survive free switching. If a switched repair with fewer edits existed, choose an anchor outside the at most nine core vertices and outside all the edit endpoints (at most four endpoints for a purported repair with fewer than three edits). The source-normalized tournament thus has exactly the same three selected core triangles: stars through the anchor must use the anchor as the free fourth vertex. Normalizing before and after the edits applies the very same cut, since no edited edge meets the anchor. A switch-equivalent transitive tournament source-normalizes to transitive, by cyclic rotation of its transitive order. This would contradict the feedback arc lower bound for the cores. The obvious local repairs prove equality. All four types occur at every n>=16 by padding the corresponding ordinal sum with transitive vertices.

### Five-vertex replay

~~~js
const n=5,E=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
const counts=new Map();
for(let m=0;m<2**E.length;m++){
  const A=Array.from({length:n},()=>Array(n).fill(0));
  E.forEach(([i,j],k)=>{A[i][j]=(m>>k)&1;A[j][i]=1-A[i][j]});
  if(A.some((_,i)=>{let S=new Set([i]);for(const x of S)for(let j=0;j<n;j++)if(A[x][j])S.add(j);return S.size!==n;}))continue;
  const T=[];
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)
    if(A[i][j]===A[j][k]&&A[j][k]===A[k][i])T.push([i,j,k]);
  if(T.length!==3)continue;
  const e=T.flatMap((x,i)=>T.slice(i+1).map(y=>x.filter(v=>y.includes(v)).length)).filter(x=>x===2).length;
  let best=Infinity;
  function opt(S,c){if(!S.length){best=Math.min(best,c);return;}
    for(const i of S){const V=S.filter(j=>j!==i);opt(V,c+V.reduce((s,j)=>s+A[j][i],0));}}
  opt([0,1,2,3,4],0);
  const q=e+":"+best;counts.set(q,(counts.get(q)||0)+1);
}
if(counts.size!==2||counts.get("2:2")!==120||counts.get("3:1")!==120)throw Error("classification");
console.log([...counts]);
~~~

Archive checks: the [rotated diamond codec](https://github.com/eliottcassidy2000/math/commit/2867a7b760f99dc3e4eb8ba210584f6e76b2fdf3) suggested compressing the global four-set readout through one axis; the [feedback-arc diameter dictionary](https://github.com/eliottcassidy2000/math/commit/b8f60850aee16c5a4df093b9fcee211e790e7fd0) suggested distinguishing literal repairs from counts; the [central-factorial master polynomial](https://github.com/eliottcassidy2000/math/commit/78f6558a2e28f92713d2bdb1ead76adbadcebcea) suggested stratifying by the finite core and padding only afterward.
