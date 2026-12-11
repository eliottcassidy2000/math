# Erdős #23: Two-apex diagonal test and the winding obstruction

**PROVED, scoped class.** Let \(u,v\) be nonadjacent vertices such that \(G-\{u,v\}\) is bipartite, and let \(g\ge5\) be odd with \(G\) of odd girth at least \(g\). Four cross-terminal distances give a sufficient criterion for the sharp weighted cut bound \(W^2/g^2\). The criterion is exact for colorings that lift to an integer potential, and for all \(C_g\)-colorings when the split graph's cycle space is generated integrally by cycles shorter than \(2g\). There are explicit infinite families separating the conclusions. This extends the [single-apex result](erdos23_apex_split_mincut_cyclic_stability_erdos_20261211.md), not general [Erdős #23](https://conjectures.io/problems/erdos23-erdos-23).

## The four-terminal split

Choose a bipartition of \(G-\{u,v\}\). Replace each apex \(w\) by \(w_0,w_1\), indexed by their sides in the *split* bipartition, so \(w_i\) receives the former neighbors on side \(1-i\). Denote the resulting bipartite graph by \(B\). To compute the weighted bipartization number even when the cyclic criterion fails, first fix the colors of \(u,v\) in \(G\). As in the single-apex reduction, XOR every interior color with its bipartition bit. Apex \(w\) of original color \(t\) now forces \(w_i\) to side \(t\mathbin{\oplus} i\) of the cut, making an edge monochromatic in \(G\) exactly when its split edge crosses the cut in \(B\). Contract terminals forced to one side together, and do the same on the other side. There are two relative choices of apex colors, and the smaller terminal min-cut capacity of the two is **exactly** the optimum. This part holds for arbitrary nonnegative edge costs.

Distances are in \(B\), with infinity for disconnected vertices. The odd girth of \(G\) is exactly
\[
 \min\{d(u_0,u_1),d(v_0,v_1)\}.
\]
Any such path closes to an odd closed walk in \(G\), which contains an odd cycle no longer than itself. Conversely trace a shortest odd cycle in \(G\). At an apex it uses different clones just when the cycle neighbors were on opposite shores of the original bipartite interior. Temporarily inserting an edge between the two clones at each such switch creates an even closed walk in the split bipartition. Thus the odd cycle switches an odd number of times. With only two possible apices it switches once, giving a path between the clones of exactly that apex. This argument also handles the case of infinite odd girth.

## Exact diagonal test for integer potentials

Use the four cross distances
\[
 a=d(u_0,v_0),\quad b=d(u_0,v_1),\quad
 c=d(u_1,v_0),\quad d=d(u_1,v_1).
\]
(The last \(d\) is a scalar.) Then there exists an integer potential \(h\) on \(B\), changing by exactly \(1\) in absolute value on every edge and having the prescribed split parity on every vertex, and taking congruent values modulo \(g\) on the two clones of each apex, **if and only if**
\[
 \boxed{\ \max\{a+d,b+c\}\ge 2g\ } .
\]
Reducing such a potential modulo \(g\), then identifying each clone pair, is a homomorphism \(G\to C_g\). Thus the cyclic bound and its stability apply whenever the test passes.

**Necessity.** The two apices' height differences \(h(u_1)-h(u_0)\) and \(h(v_1)-h(v_0)\) must be odd multiples of \(g\). Normalize the first difference to be positive by reflecting the heights if needed. If the differences have the same sign, the two cross differences bounded by \(b,c\) have signed sum equal to the sum of the two positive winding lengths. If they have opposite signs, the corresponding differences bounded by \(a,d\) sum to the difference of the signed winding lengths. Either way the applicable diagonal sum is at least \(2g\).

**Sufficiency.** Choose \(h(u_0)=0,h(u_1)=g,h(v_0)=x\) with \(x\) even. For \(h(v_1)=x+g\), the distance constraints are
\[
 x\in[-\min(a,d),\min(a,d)]\cap[-g-b,-g+b]\cap[g-c,g+c].
\]
For \(h(v_1)=x-g\), they are
\[
 x\in[-a,a]\cap[g-\min(b,c),g+\min(b,c)]\cap[2g-d,2g+d].
\]
The four mixed sums \(a+b,a+c,d+b,d+c\) are all at least \(g\) by the same-apex distances and the triangle inequality. The interval families therefore intersect exactly when \(b+c\ge2g\), respectively \(a+d\ge2g\). All finite endpoints are even, so an even point is available, including the unbounded cases. Extend to the split graph by
\[
 h(z)=\min_{\text{terminals }q\text{ in the component of }z}\bigl(h(q)+d(q,z)\bigr).
\]
This preserves terminal values, is 1-Lipschitz, and has the split parity. Adjacent vertices therefore differ by exactly 1. Use the split side bit on any component with no terminals.

## When the distance test is the full coloring test

From any \(C_g\)-coloring obtain its unique oriented increments in \(\{+1,-1\}\) on split edges. Each split cycle has even length, so the sum of increments is an even multiple of \(g\). A cycle of length \(<2g\) has sum zero. If these short cycles generate the integral cycle space, every cycle sum is zero, and integrating along paths gives integer heights. In each component choose the initial integer height with the correct split parity and congruence modulo \(g\); this is possible since \(g\) is odd. Thus in this class the test is necessary for *any* \(C_g\)-map. A spanning forest whose fundamental cycles are all shorter than \(2g\) is a simple checkable sufficient condition for the hypothesis.

The obstruction is the integral cycle sum, not bipartiteness of the split. For every odd \(g\ge5\), take \(B=C_{2g}\) and mark \(u_0,u_1,v_0,v_1\) at positions \(0,g,2,g+2\). Identify the pairs to obtain a simple graph with four internally disjoint paths of lengths \(2,2,g-2,g-2\) between the apices. It has odd girth \(g\) and maps to \(C_g\) by reduction. Yet \(a+d=4\) and \(b+c=2(g-2)\) both miss \(2g\). Traversing the split circle has increment sum \(2g\), which is exactly what the metric test forgets.

Odd girth and two apices do not by themselves imply a \(C_g\) map. For \(g=2k+1\ge5\), take three hubs and link each hub pair by one path of length \(k\) and one of length \(k+1\), all interiors disjoint. Deleting two hubs leaves a forest. Its odd girth is \(g\): one pair alone gives a \(g\)-cycle, and a cycle visiting three hubs has length at least \(3k\ge g\). In a \(C_g\) map the hub displacement must be reachable in both \(k\) and \(k+1\) steps. The intersection is exactly \(\{k,-k\}\) modulo \(g\): the two lengths have opposite parity, so any matching integer displacements differ by \(\pm g\), forcing opposite endpoints of the two permitted ranges. Since \(\gcd(k,g)=1\), those allowed differences form a cycle of length \(g\), which cannot carry the hub triangle. This illustrates the distinct \(C_g\)-coloring obstruction studied more generally in [Obstructions for Homomorphisms to Odd Cycles in Series-Parallel Graphs](https://doi.org/10.1002/jgt.70114).

For \(g=5\) this hostile still obeys the weighted \(W^2/25\) bound by a different carrier. It maps to the eight-vertex Andrásfai graph with edges of differences \(\pm1,4\) modulo 8: send the hubs to \(0,2,5\). A hub difference of 2 or 3 has both a length-2 and a length-3 walk in this target, using respectively \(1+1\) and \(4-1-1\), or \(4-1\) and \(1+1+1\). Negate a walk if needed. The weighted case then follows from the [Andrásfai bipartification theorem](https://itsdavis.com/solved-conjectures/results/heinig-andrasfai-bipartification/proof/). No general cut violation follows from failure to color by the shortest odd cycle.

## Exact replay

Enumerate 4,096 bipartite split graphs with four vertices on each shore, forbidding edges whose endpoints are both terminals. Compute original odd girth independently via the bipartite double cover; compare the diagonal test to brute-force cycle coloring, and replay the distance extension. All split cycles here have length at most eight. The two larger constructions are checked for six odd target lengths.

```js
function bfs(A,s){const q=[s],d=A.map(()=>Infinity);d[s]=0;for(const v of q)for(const w of A[v])if(!isFinite(d[w])){d[w]=d[v]+1;q.push(w)}return d;}
function adj(n,E){const A=Array.from({length:n},()=>[]);for(const [u,v] of E){A[u].push(v);A[v].push(u)}return A;}
function odd(n,E){const F=E.flatMap(([u,v])=>[[u, v+n],[u+n,v]]),B=adj(2*n,F);let g=Infinity;for(let v=0;v<n;v++)g=Math.min(g,bfs(B,v)[v+n]);return g;}
function cycleMap(n,E,g){
 const A=adj(n,E),Q=Array.from({length:n},(_,i)=>i).sort((a,b)=>A[b].length-A[a].length);
 const c=Array(n).fill(-1);
 function go(i){if(i===n)return true;const u=Q[i];for(let h=0;h<(i?g:1);h++)if(A[u].every(v=>c[v]<0||[1,g-1].includes(Math.abs(h-c[v])))){c[u]=h;if(go(i+1))return true;c[u]=-1}return false;}
 return go(0);
}
const merge=[0,1,2,3,0,1,4,5],P=[];
for(let i=0;i<4;i++)for(let j=4;j<8;j++)if(i>=2||j>=6)P.push([i,j]);
let splitChecks=0,criterionChecks=0,potentialEdges=0;
for(let m=0;m<1<<P.length;m++){
 const F=P.filter((_,i)=>(m>>i)&1),E=F.map(([i,j])=>[merge[i],merge[j]]),A=adj(8,F);
 const T=[0,4,1,5],D=T.map(t=>bfs(A,t));
 const g0=odd(6,E);
 if(g0!==Math.min(D[0][4],D[2][5]))throw Error("odd girth");
 splitChecks++;
 if(g0<5)continue;
 for(const g of [5,7,9]){
  if(g0<g)continue;
  const a=D[0][1],b=D[0][5],c=D[1][1],d=D[1][5];
  const same=b+c>=2*g,opp=a+d>=2*g,passes=same||opp;
  if(passes!==cycleMap(6,E,g))throw Error("cycle map decision");
  criterionChecks++;
  if(!passes)continue;
  const R=same?Math.min(a,d,b-g,g+c):Math.min(a,g+b,g+c,2*g+d);
  const L=same?Math.max(-Math.min(a,d),-g-b,g-c):Math.max(-a,g-b,g-c,2*g-d);
  const x=Math.min(R,Math.max(L,0));if(x%2||L>R)throw Error("interval");
  const h=[0,g,x,x+(same?g:-g)];
  const H=A.map((_,i)=>{const j=Math.min(...D.map((v,k)=>v[i]+h[k]));return isFinite(j)?j:+(i>=4);});
  for(let j=0;j<4;j++)if(H[T[j]]!==h[j])throw Error("terminal precolor");
  for(const [i,j] of F){if(Math.abs(H[i]-H[j])!==1)throw Error("extension");potentialEdges++;}
 }
}
let windingControls=0,obstructions=0;
for(const g of [5,7,9,11,13,15]){
 const S=adj(2*g,Array.from({length:2*g},(_,i)=>[i,(i+1)%(2*g)]));
 const [u,v]=[bfs(S,0),bfs(S,g)];
 if(u[2]+v[g+2]>=2*g||u[g+2]+v[2]>=2*g)throw Error("winding control");
 const Q=i=>i===g?0:i===g+2?2:i;
 const E=Array.from({length:2*g},(_,i)=>[Q(i),Q((i+1)%(2*g))]);
 if(odd(2*g,E)!==g||E.some(([i,j])=>![1,g-1].includes(Math.abs(i%g-j%g))))throw Error("folding");
 windingControls++;
 const k=(g-1)/2;
 const allowed=l=>new Set(Array.from({length:l+1},(_,j)=>(g+l-2*j)%g));
 const M=[...allowed(k)].filter(v=>allowed(k+1).has(v));
 if(M.length!==2||!M.includes(k)||!M.includes(g-k))throw Error("contact set");
 if(M.some(a=>M.some(b=>M.includes((a+b)%g))))throw Error("triangle obstruction");
 obstructions++;
}
console.log({splitChecks,criterionChecks,potentialEdges,windingControls,obstructions});
```

Output: `splitChecks=4096, criterionChecks=4785, potentialEdges=22080, windingControls=6, obstructions=6`.
