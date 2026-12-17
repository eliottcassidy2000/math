# Tournament cycle memory after cyclic faces are filled: the 3→5 sheet

The [binary tournament register](https://github.com/eliottcassidy2000/math/blob/1d04549f582bf0a23369b9c085d5a74d8008a4cf/research/geodesic-rotation-parity-tournament-hypergraph-memory-atlas.md) gives a chain-level lift and reverse. This closes its next question: exactly which new cycles survive **after** cyclic triangles have been filled? The answer keeps a literal 3→5 sheet phenomenon, but not an identification of tournament sizes with Platonic solids.

## A 3→5 sheet and an obstruction to capping it

Let K(T) contain all vertices and all edges of T, and fill exactly the directed cyclic triples. The 3-carousel fills one triangle, hence is a disk. The 5-carousel (each vertex beats the next two) fills precisely 013,023,024,124,134. Each vertex link is a four-vertex path; the edges in exactly one face form the 5-cycle of step-one arcs. Consequently the complex is a connected compact surface with a single boundary circle and Euler characteristic 5−10+5=0. It is a **Möbius strip**. Its unique nonzero binary homology class is detected by the orientation double cover. The boundary is twice the core integrally, hence zero over F₂. The 7-carousel already has degree-three vertices in its links and is not a surface.

One cannot cap that Möbius strip by adding one new tournament vertex and filling the five triangles over its boundary. The link of *every* vertex in a cyclic-face complex is bipartite: a cyclic triangle through the pivot must use one incoming and one outgoing neighbor. It cannot contain the required odd boundary cycle. Capping a Möbius strip gives a projective plane as a space, but this six-vertex cap cannot be implemented by an unmarked tournament. This is a literal obstruction, distinct from the antipodal sheet in the geodesic walk.

## Exact homology of a tournament block refinement

Refine T by tournaments T_i on blocks of size 1+d_i, all cross arcs inherited from T. Let L_i be the graph on all other old vertices, with edge jk iff ijk is cyclic; count isolated vertices too. Write c_i=#components of L_i, l_i=dim H₁(L_i), and t_ij for the count of old cyclic triangles through edge ij. All dimensions below are over F₂, and h_q(i)=dim H_q(K(T_i)). The exact changes are
```
Δβ₁ = Σ_i [h₁(i) + d_i c_i] + Σ_{i<j : t_ij=0} d_i d_j.
Δβ₂ = Σ_i [h₂(i) + d_i l_i]
      + Σ_{i<j} d_i d_j max(t_ij−1,0)
      + Σ_{ijk cyclic} d_i d_j d_k.
```
Thus an uncovered coarse edge carries independent pair details in H₁; a covered edge annihilates them there, but each additional triangle using the edge contributes a pair detail in H₂. The vertex factor is the actual cyclic link, not just the degree of i.

**Proof.** Split the free vertex space on each block as F₂ a_i ⊕ D_i with ε(a_i)=1 and D_i=ker ε. Across blocks the chain group is the tensor of the indicated spaces for each old simplex: a cyclic fine triangle is either internal or lies above three distinct cyclic owners. On the cross tensors the differential deletes a factor by its augmentation. The summand with only a_i is K(T). The other summands split according to the set of owners on which the factors lie in D_i, and internal chains belong with their single owner.

- In the single-owner sector i, split the boundary from internal edges onto D_i. A canonical right inverse is coning with the 0-chain a_i, using the complete internal edge graph. Now change each cross-edge copy of D_i by this right inverse, making it a cycle. Internal homology remains, and the cross triangle map is D_i tensored with the incidence map of L_i. It contributes unreduced H₀(L_i) in degree one and H₁(L_i) in degree two.
- In the two-owner sector ij, t_ij copies of D_i⊗D_j in degree two map onto the single degree-one copy by summation, with the source absent when t_ij=0.
- In the three-owner sector every cyclic old triple contributes D_i⊗D_j⊗D_k in degree two, with zero boundary.

This gives actual split pieces; the choices can be transported by any symmetry fixing the chosen a_i. For transitive internal blocks of a common size k on either the 3- or 5-carousel, the links are connected and all old edges are covered, so the new surviving degree-one details number n(k−1), n=3 or 5. Before filling, the independent-detail counts are much larger. At order five the old Möbius core therefore survives alongside the n(k−1) new local classes. This is an exact comparison to the geodesic register, not a statement about minimum physical reads.

## Replay

All 16,932 combinations of old tournaments through four vertices with singleton, transitive pair, transitive triple, or cyclic triple fibers are compared against direct boundary-matrix rank.

```js
function adj(n,mask){let t=0,g=Array.from({length:n},()=>Array(n).fill(0));for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){g[i][j]=mask>>t++&1;g[j][i]=1-g[i][j];}return g;}
function tri(g){let T=[];for(let i=0;i<g.length;i++)for(let j=i+1;j<g.length;j++)for(let k=j+1;k<g.length;k++)if(g[i][j]===g[j][k]&&g[j][k]===g[k][i])T.push([i,j,k]);return T;}
function betti(g){const n=g.length,edge=(i,j)=>BigInt(j*(j-1)/2+i),T=tri(g),B=new Map();
for(const [i,j,k] of T){let v=(1n<<edge(i,j))^(1n<<edge(i,k))^(1n<<edge(j,k));while(v){const w=v&-v;if(!B.has(w)){B.set(w,v);break;}v^=B.get(w);}}
return [(n-1)*(n-2)/2-B.size,T.length-B.size];}
function predict(g,M){const n=g.length,d=M.map(x=>x.length-1),f=tri(g),L=Array.from({length:n},()=>[]),t=Array.from({length:n},()=>Array(n).fill(0));let [h,H]=betti(g);
for(const [a,b,c] of f){L[a].push([b,c]);L[b].push([a,c]);L[c].push([a,b]);t[a][b]++;t[a][c]++;t[b][c]++;H+=d[a]*d[b]*d[c];}
for(let i=0;i<n;i++){const s=Array.from({length:n},(_,j)=>j),find=x=>{while(s[x]!==x)x=s[x];return x};for(const [u,v] of L[i])s[find(u)]=find(v);
const nc=new Set(s.filter((_,j)=>j!==i).map(find)).size,[x,y]=betti(M[i]);h+=x+d[i]*nc;H+=y+d[i]*(L[i].length-(n-1)+nc);
for(let j=i+1;j<n;j++){if(!t[i][j])h+=d[i]*d[j];else H+=d[i]*d[j]*(t[i][j]-1);}}return [h,H];}
function blow(g,M){const a=M.flatMap((x,i)=>x.map((_,j)=>[i,j]));return a.map(([i,j])=>a.map(([k,l])=>i===k?M[i][j][l]:g[i][k]));}
let cases=0;for(let n=1;n<=4;n++)for(let w=0;w<2**(n*(n-1)/2);w++){const g=adj(n,w);
for(let t=0;t<4**n;t++){const M=Array.from({length:n},(_,i)=>{const d=(t>>2*i)&3;return d<2?adj(d+1,0):adj(3,d===2?0:5);});
if(betti(blow(g,M)).join()!==predict(g,M).join())throw Error([n,w,t]);cases++;}}
if(cases!==16932)throw Error(cases);console.log(cases);
```
