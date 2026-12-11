# Three-flag carriers remain APX-hard at four-vertex blocks

The [three-flag matching reduction](https://github.com/eliottcassidy2000/math/commit/c50734f27c6ac3274efabcb5f703be6f3732a498) proves NP-completeness using six-vertex blocks. The following stronger promise result complements [Euler's harmonic approximation](https://app.slack.com/archives/C0CR5PHT4LR/p1797004907166379): three flags are APX-complete even when their lower blocks have size at most two and their upper blocks have size at most four, before the final global connectivity level. This in particular rules out a polynomial-time approximation scheme unless P=NP. Edge weights still use only 2,3,5 to exponents at most two on a complete host.

## A proper three-color graph for vertex cover

Start with a nonempty graph G of maximum degree three and no isolated vertices, and write n=|V|, m=|E| and c for its number of components. [Alimonti and Kann](https://www.sciencedirect.com/science/article/pii/S0304397598001583) proved APX-completeness of minimum vertex cover at degree three. Replace every edge uv by a length-three path u-x-y-v to get F. Choose the colors of the incident ends at each old vertex to be distinct, independently of other old vertices. The middle edge on a path can use a third color distinct from both end colors. Thus F has a proper three-edge-coloring even if G itself did not.

If an old endpoint of a path is in the cover, one internal vertex suffices and is necessary. If neither is in it, both internal vertices are necessary. Choosing the old part S of a cover therefore costs optimally \(m+|S|+u(S)\), where u(S) is the number of uncovered old edges. Add one endpoint for each such edge to get a cover of G of size at most |S|+u(S). Conversely an old cover realizes no uncovered edges. Hence the exact offset is \(\tau(F)=m+\tau(G)\). More generally, a cover of F of size b recovers a cover of G of size at most b−m.

## A linear triple system with degree at most two

Put one triple t_v for each vertex v of F. Its coordinate of type i is the label of its incident color-i edge, shared with the triple at the other endpoint. If v has no color-i edge, give t_v a new coordinate of type i and add one dummy triple sharing it, with two private coordinates on the other sides. The dummy is forced into every triple cover by either private coordinate, so it satisfies the missing-color coordinate without forcing t_v.

This tripartite triple system is linear: original triples share at most one edge label, and a dummy shares just its own marked coordinate with one original triple. Every coordinate appears at most twice, and every cover consists of all dummies and a cover of F. There are 3n dummies: F has n+2m vertices and 3m edges, so the number of missing colored incidences is \(3(n+2m)-6m=3n\). Therefore in the notation of the earlier shore construction, \(|T|=4n+2m\), \(|U|=9n+3m\), and \(\rho(H)=3n+m+\tau(G)\). The triple-intersection graph still has c components.

Applying the exact carrier cost formula gives
\[
 \operatorname{OPT}_{\rm carrier}=9n+7m+c-1+\tau(G).
\]
The maximum coordinate degree two makes each lower shore block size at most two and each union block at most four. Because lower blocks are pairs or singletons, all within-shore edges used by the baseline are actually forced. The only optimization is which cross-shore edges can be shared across the three flags.

## Approximation transfer

Given any feasible carrier of size C, remove from its count the mandatory shore baseline and at least c−1 cross-component edges. Map each coordinate-serving cross edge a_t b_s to the triple t, enlarging its coverage to all three coordinates of t. This gives a triple cover of size at most \(C-2(3|T|-|U|)-(c-1)\). Discard the forced dummies, take the old part of the resulting cover of F, and add one endpoint for each uncovered old edge as above. The recovered cover of G has size at most \(C-(9n+7m+c-1)\). Thus its additive excess above optimum is at most the carrier's additive excess.

Also \(n\le2m\), \(c\le n\), and \(\tau(G)\ge m/3\), so the optimum carrier cost is at most \(82\tau(G)\). These bounds give an L-reduction and transfer APX-hardness. Membership in APX follows even by taking the union of one qualifying tree for each flag (at most factor three), without needing the stronger harmonic bound.

## Replay

46 labeled non-isolated graphs through four vertices. The code independently enumerates vertex covers both before and after subdivision, checks proper coloring, and independently counts the original triples needed after the forced dummies enter.

~~~js
const pop=n=>n.toString(2).replaceAll('0','').length;
function vc(N,E){let best=N;for(let m=0;m<2**N;m++)if(pop(m)<best && E.every(([u,v])=>(m>>u&1)||(m>>v&1)))best=pop(m);return best;}
let checks=0;
for(let n=2;n<=4;n++){
 const E0=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E0.push([i,j]);
 for(let mask=1;mask<2**E0.length;mask++){
  const E=E0.filter((_,i)=>mask>>i&1),m=E.length,d=Array(n).fill(0);
  E.forEach(([u,v])=>{d[u]++;d[v]++;});if(d.includes(0))continue;
  let F=[], next=Array(n).fill(0);
  for(let i=0;i<m;i++){
   const [u,v]=E[i],x=n+2*i,y=x+1,c=next[u]++,e=next[v]++;
   F.push([u,x,c],[x,y,[0,1,2].find(t=>t!==c&&t!==e)],[v,y,e]);
  }
  const N=n+2*m,T=Array.from({length:N},()=>Array(3).fill(null));let lab=0;
  for(let [u,v,c] of F){if(T[u][c]!==null||T[v][c]!==null)throw Error('not proper');T[u][c]=T[v][c]=lab++;}
  for(let u=0;u<N;u++)for(let c=0;c<3;c++)if(T[u][c]===null){
   let row=Array.from({length:3},()=>lab++);
   T[u][c]=row[c];T.push(row);
  }
  const dummy=T.length-N;
  if(dummy!==3*n)throw Error('stub count');
  if(T.some((u,i)=>T.slice(i+1).some(v=>v.filter((a,j)=>a===u[j]).length>1)))throw Error('not linear');
  const forced=new Set(T.slice(N).flat());
  const req=new Set(T.flat().filter(x=>!forced.has(x)));
  let best=N;
  for(let z=0;z<2**N;z++){
   if(pop(z)>=best)continue;let covered=new Set();
   for(let j=0;j<N;j++)if(z>>j&1)for(let x of T[j])covered.add(x);
   if([...req].every(x=>covered.has(x)))best=pop(z);
  }
  const tau=vc(n,E);
  if(vc(N,F)!==m+tau||best!==tau+m)throw Error('repair offset');
  checks++;
 }
}
console.log({checks});
~~~
