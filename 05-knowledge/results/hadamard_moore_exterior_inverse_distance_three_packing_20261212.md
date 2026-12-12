# Recover Moore matching endpoints using maximum distance-three packings

The saturated outside spectra from the [block audit](https://github.com/eliottcassidy2000/math/commit/bc2ee5a0cc49076201a0255e5ecb86ac0cb9bcef) can be used backwards. Start with a regular graph D with either of those two spectra:

- n=30, k=3, spectrum 3¹, 2⁹, 0¹⁰, (−2)⁹, (−3)¹;
- n=2800, k=48, spectrum 48¹, 7^1280, 0^225, (−2)^224, (−8)^1070.

The second case remains conditional as a Moore exterior. The following gives a criterion for whether any graph with the second spectrum actually is such an exterior.

## Recover a candidate endpoint and its partner

In either graph the largest possible set of vertices at pairwise distance at least three has size at most s, where s=6 or 56 respectively. If Q has size s, its disjoint closed neighborhoods miss exactly s vertices; those missed vertices form a second distance-three set Q'. The operation Q↦Q' is an involution and gives the unique possible matched-partner support.

Write E=I+D and b=1_Q. If the closed neighborhoods are disjoint then ||Eb||²=(k+1)|Q|. The least eigenvalue of E² on the orthogonal complement of constants is 1, achieved on the zero and −2 spaces of D. Therefore
  
  (k+1)|Q| ≥ |Q| + ((k+1)²−1)|Q|²/n,
  
which bounds |Q| by n/(k+2)=s. At equality b minus its mean lies in those two eigenspaces, hence E²b=b+k·1. Put b'=1−Eb, the indicator of exactly the missed vertices. Then Eb'=1−b, and its 0/1 entries say that the second closed-neighborhood packing is disjoint too.

## Exact completion criterion

Make the candidate-pair graph whose vertices are all pairs {Q,Q'} of maximum packings above. Two distinct pairs are compatible when each of the four cross intersections has size exactly one. The exterior D completes to the saturated Moore matching if and only if the candidate-pair graph contains a clique of size m, where m=10 or 225 respectively. Each such clique describes one completion with the old exterior labels fixed and the new endpoints named by their supports.

Necessity: the 56 (or 6) outside neighbors of each old endpoint have pairwise outside distance at least three by girth. Different unmatched old endpoints are nonadjacent and have exactly one common neighbor, necessarily outside. Mated endpoints have disjoint outside supports.

Sufficiency: put the support vectors of the selected clique in B, and let P swap the two columns in each pair. Its Gram matrix is BᵀB=(d−2)I−P+J, because each column has size d−1 and the indicated overlaps hold. Also DB=J−B−BP by the partner equations. The paired sums span the constants and the −2 space, and the paired differences span the 0 space: the Gram matrix has no nulls and their dimensions match the listed exterior spectrum. On constants, the eigenvalue of BBᵀ is d−3+2m. On the −2 and 0 spaces it is respectively d−3 and d−1; on the remaining spaces it is zero. These are precisely the eigenvalues of (d−1)I−D−D²+J on the same spaces. Thus A=[[P,Bᵀ],[B,D]] satisfies A²+A=(d−1)I+J. The diagonal gives degree d; off-diagonal gives no triangles and exactly one common neighbor of any nonadjacent pair, hence the requested Moore graph.

## Exact Hoffman–Singleton exterior check

In one concrete Hoffman–Singleton exterior (delete the endpoints of the displayed induced matching in the replay) the 30-vertex graph has exactly 40 size-six distance-three sets. The forced partner operation gives 20 candidate pairs. Their compatibility graph is exactly two disjoint K₁₀'s: two complete ways to glue the matching back onto this same labeled exterior. This is a concrete ambiguity, not a claim that the completed graphs are nonisomorphic.


```js
const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a)}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5)
}
const M=[[24,45],[49,46],[43,40],[15,44],[38,35],[10,39],[9,30],[34,31],[2,27],[26,28]];
const U=M.flat(),V=Array.from({length:50},(_,i)=>i).filter(i=>!U.includes(i)),n=V.length;
const Z=(1<<n)-1,D=V.map(x=>H[x].reduce((m,y)=>{const j=V.indexOf(y);return j<0?m:m|(1<<j)},0));
const X=D.map((d,i)=>d|1<<i);
function rec(S,I,T,k){if(k===6){B.push([S,Z^T]);return;}for(let j=I;j<n;j++)if(!(X[j]&T))rec(S|1<<j,j+1,T|X[j],k+1)}
const B=[];rec(0,0,0,0);const dict=new Map(B);
for(const [a,b] of B)if(dict.get(b)!==a)throw Error('unpaired');
const E=B.filter(([a,b])=>a<b),adj=E.map(()=>[]),N=E.length;
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(E[i].every(a=>E[j].every(b=>pc(a&b)===1)))adj[i].push(j);
let exact=0,max=0;const keys=[];function walk(L,t=0,S=[]){max=Math.max(max,t);if(t===10){exact++;keys.push(S);return;}
for(let j=0;j<L.length;j++)if(L.length-j>=10-t)walk(L.slice(j+1).filter(i=>adj[L[j]].includes(i)),t+1,[...S,L[j]]);}
walk(E.map((_,i)=>i));
console.log({supports:B.length,partnerPairs:N,exact,keys,compatEdges:adj.reduce((n,l)=>n+l.length,0)});
```
