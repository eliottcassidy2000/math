# The high-codegree remainder of Erdős #600 contains marked private-tip grids

[Gauss's exact-three benchmark](https://github.com/eliottcassidy2000/math/commit/2722dcbc86b4bdb2a688ed66ad8224520854959c) gives a stronger linear edge bound by exploiting its constant codegree. The [codegree-three panel atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/9908bb5a663c9b4d2d5acf941ac647e18c83cab5/abstract-concepts/erdos600-codegree-three-clean-panel-repair.md) explains why very large witness sets evade the repair. A density count, which does not use a signature commutator, both rules out bounded *variable* codegrees and locates concrete high-codegree geometry.

Let G be a one-page graph on n vertices. Delete an arbitrary exceptional set X of s vertices and let M=e(G[V−X]), N=n−s. All subsequent adjacency calculations are marked by this remaining vertex set; old triangle tips are taken in the original graph.

## Upper bounded, but not necessarily constant, codegrees

If every remaining nonedge has at most C common neighbors in the original graph and C≥1, then every pair in the induced graph has codegree at most C. Summing wedges and using convexity at average degree d=2M/N gives
```
N d(d−1)/2 ≤ Σ_v binom(d(v),2) ≤ C binom(N,2).
```
Thus e(G)≤sn+N(1+√(1+4C(N−1)))/4. This O(n^(3/2)) bound for bounded C,s is weaker than Gauss's O(n) bound under exact-three assumptions, but it allows zero and any bounded mixture of codegrees. It already rules out a bounded two-page gap in this enlarged model: the same tensor K₃ construction in Gauss's note gives F₂(n)=Ω(n^(1+log₃2)), with exponent strictly above 3/2. The bound also rules out any C=o(n^(2log₃2−1)) for bounded s and g.

## Where the missing density goes

For every integer h≥2 there is an h-set A in V−X whose common-neighbor set B in V−X has size at least
```
N binom(floor(2M/N),h) / binom(N,h)
```
(when h≤N). Count pairs (v,A⊂N(v)) and average over A, using discrete convexity. Whenever |B|≥2, A and B are disjoint independent sets: an edge within either shore would already have at least two pages from the other. Each cross edge ab has its own triangle tip t_ab outside A∪B. That tip meets exactly one vertex of each shore: a second vertex of A would give edge bt_ab two pages, and a second from B gives the symmetric contradiction. Thus the h×|B| tips are all distinct. Tips in the same row or column are mutually nonadjacent, since each vertex link in a one-page graph is a matching. Edges between tips in different rows and columns are **not** controlled.

In a hypothetical bounded-gap sequence, the [formalized Ruzsa–Szemerédi lower construction](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Combinatorics/Extremal/RuzsaSzemeredi.html#SimpleGraph.ruzsaSzemerediNumberNat_asymptotic_lower_bound) gives e(G)≥n²exp(−O(√log n)), up to constant factors, because the two-page maximum is at least the one-page maximum. Removing bounded X preserves that density scale. For fixed h the marked grid has |B|=n^(1−o(1)); taking h=floor(c√log n) for a sufficiently small absolute c still gives |B|≥√n for large n. This follows by bounding the binomial quotient below by (d/(2N))^h once floor(d)−h+1≥d/2. If tips are also required outside X, discard at most s columns, one per exceptional tip (a tip occurs at most once). In particular the root choices can avoid a bounded low-codegree cover without forgetting the tips.

**Remaining barrier:** a large marked grid is guaranteed, but its other adjacencies, especially between tip rows and from tips into the ambient graph, may create unwanted additional pages. This supplies actual carriers for the high-codegree case, not a proof that the guarded prism repair can be placed there, and not a solution of #600.

## Replay

```js
function replay(){
 let checks=0,grids=0;
 const choose=(n,k)=>{let u=1;for(let j=1;j<=k;j++)u=u*(n-j+1)/j;return Math.round(u);};
 function check(A,Y){
  const N=Y.length,V=A.map((_,i)=>i),deg=Y.map(y=>Y.filter(v=>A[y][v]).length);
  const avg=Math.floor(deg.reduce((a,b)=>a+b,0)/N);
  for(let h=2;h<=Math.min(3,N);h++){
   let high=0;
   function scan(I,start){
    if(I.length<h){for(let j=start;j<N;j++)scan([...I,Y[j]],j+1);return;}
    const B=Y.filter(y=>I.every(x=>A[x][y]));high=Math.max(high,B.length);
    if(B.length>=2){
     const tips=[];
     for(const i of I)for(const j of B){
      if(I.some(u=>A[u][i])||B.some(v=>A[v][j]))throw Error("side edges");
      const S=V.filter(w=>A[i][w]&&A[j][w]);
      if(S.length!==1||I.includes(S[0])||B.includes(S[0])||
          I.filter(x=>A[x][S[0]]).length!==1||B.filter(y=>A[y][S[0]]).length!==1)throw Error("tip");
      tips.push(S[0]);
     }
     if(new Set(tips).size!==tips.length)throw Error("repeated tip");grids++;
    }
   }
   scan([],0);if(high*choose(N,h)<N*choose(avg,h))throw Error("averaging");checks++;
  }
 }
 for(let n=3;n<=6;n++){
  const V=Array.from({length:n},(_,i)=>i), E=V.flatMap(i=>V.slice(i+1).map(j=>[i,j]));
  for(let m=0;m<1<<E.length;m++){
   const A=V.map(()=>V.map(()=>0));for(let k=0;k<E.length;k++)if(m>>k&1){
    const [i,j]=E[k];A[i][j]=A[j][i]=1;
   }
   if(E.some(([i,j])=>A[i][j]&&V.filter(k=>A[i][k]&&A[j][k]).length!==1))continue;
   check(A,V);for(const i of V)check(A,V.filter(j=>i!==j));
  }
 }
 for(let h=2;h<=4;h++)for(let t=2;t<=5;t++){
  const n=h+t+h*t,V=Array.from({length:n},(_,i)=>i),A=V.map(()=>V.map(()=>0));
  function put(i,j){A[i][j]=A[j][i]=1;}
  for(let i=0;i<h;i++)for(let j=0;j<t;j++){const z=h+t+i*t+j;put(i,h+j);put(i,z);put(h+j,z);}
  check(A,V);
 }
 return [checks,grids];
}
if(replay().join()!=="2090,165")throw Error("check count");
```
