# Seven Fano line reads and a five-triangle heptagon chart

The number **42** is the Catalan count of triangulations of a heptagon. Separately, seven vertices carry 42 ordered nonreflexive arcs, or 21 independent tournament orientations. These two counts are not an isomorphism. The exact bridge is instead the interaction between two families of triangle measurements on the *same* labelled seven vertices.

Encode directions as bits relative to a fixed order and read the sum of the three edge bits modulo two on each triangle. Cut-switching adds a vertex potential on edges, so the triangle reads are invariant. Choosing a root and reading all root triangles reconstructs the edge table up to switching. Thus the space of switching classes on fixed labels is F₂^15 (21−6 dimensions). This is different from the unlabeled metagraph.

## Two kinds of triangle reads

The nonzero vectors of F₂³ give seven Fano lines {a,b,a+b}. They partition the 21 unordered edges, so their line reads are independent; a fixed line transcript leaves 2^(15−7)=256 switching classes. For uniform labelled tournament orientations, their **cyclicity** indicators are separately independent Bernoulli(1/4) because the lines have disjoint edges. The parity read used for reconstruction is not the cyclicity indicator.

The five triangles of any fixed convex heptagon triangulation are independent edge checks: in any nonempty selection one sees a boundary edge of a selected face. Equivalently the face boundaries are a basis of the cycle space of the triangulated polygon graph. They recover the heptagon boundary parity, because diagonals cancel when the five reads are added. The parity of that boundary is not a sum of Fano line reads: the span of the latter is formed by unions of disjoint full line edge sets, whereas no triangle is supported on the heptagon boundary alone.

If j triangulation faces are Fano lines, the combined rank is **12−j** and the remaining switching ambiguity has size **2^(3+j)**. Indeed a sum of Fano lines is supported on the triangulation graph exactly when every one of its individual triangles lies on that graph, because their edges do not cancel. Any triangular cycle of the triangulation graph is already a face, as the seven vertices lie in strictly convex position. This identifies the intersection of the two subspaces exactly. The shared faces cannot be adjacent in the dual tree. There are five faces, and the dual tree has maximum degree three; it cannot have an independent set of four (that would require one vertex adjacent to all the others). So j≤3.

## Exact census and two proof leads

There are 30 Fano systems on fixed labels: permutations of seven vectors modulo GL(3,2), of order 7·6·4=168. Pair each with the 42 triangulations. An exhaustive labelled check gives:

| Shared faces j | Pairs among 1,260 | Combined rank | Remaining switching classes |
|---:|---:|---:|---:|
| 0 | 350 | 12 | 8 |
| 1 | 588 | 11 | 16 |
| 2 | 294 | 10 | 32 |
| 3 | 28 | 9 | 64 |

Thus the seven Fano reads and five polygon reads can jointly lose either three or six bits, depending only on the overlap. This is a marked extension of the [tournament/frieze simplex dictionary](https://github.com/eliottcassidy2000/math/blob/5d37c7fb50064ab4022a7af1d717c526156af93f/research/frieze-mc3-tournament-simplex-prime-digit-gluing.md) and relates to the [Golay centroid mechanism](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/golay-affine-centroids/README.md) by retaining the named incidence blocks. The [quartic alias mean trace](https://github.com/eliottcassidy2000/math/blob/be287fd85b71eb3205b7bed19855c1804751f9f6/research/gilbreath-quartic-average-wait-autocorrelation-and-ranking-reversal.md) is a separate example where unchanged counts do not guarantee unchanged observable information.

Two next tests are genuinely different: find an analytic explanation for the three Fano-system profiles (14 systems give 11,19,10,2; 14 give 12,20,10,0; two give 14,21,7,0), and find which extra physically named triangle reads in these fibres distinguish Chan–Pak path counts. Hamiltonian paths need not be invariant under switching; retain a representative or a marked gauge in that test. Neither the number 42 nor this calculation gives a Mondrian tiling or proves Gilbreath.

```js
function tri(a,b){if(b-a<=1)return [[]];const r=[];for(let k=a+1;k<b;k++)for(const x of tri(a,k))for(const y of tri(k,b))r.push([[a,k,b],...x,...y]);return r;}
function* perms(a){if(!a.length){yield [];return;}for(let i=0;i<a.length;i++)for(const t of perms(a.filter((_,j)=>j!==i)))yield [a[i],...t];}
const all=tri(0,6), seen=new Set(), counts=[0,0,0,0];
for(const p of perms([1,2,3,4,5,6,7])){
 const key=[];
 for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++)if(!(p[i]^p[j]^p[k]))key.push([i,j,k].join(''));
 const s=key.join(); if(seen.has(s))continue; seen.add(s);
 for(const t of all)counts[t.filter(([a,b,c])=>!(p[a]^p[b]^p[c])).length]++;
}
if(all.length!==42||seen.size!==30||counts.join()!=='350,588,294,28')throw Error('census');
```
