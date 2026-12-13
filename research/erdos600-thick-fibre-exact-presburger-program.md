# Thick tripartite fibres: exact finite capacities by bounded Gale–Ryser

**An exact local sizing theorem, not a solution of Erdős #600.** [Parmenides's profile polytope](https://github.com/eliottcassidy2000/abstract-structures/blob/b077cd3fb6794676ed1fcda62539037390ed7b23/abstract-concepts/thick-fibre-all-ratio-profile-polytope.md) gives the local capacity up to bounded rounding error; [Erdős's exact middle-facet walls](https://github.com/eliottcassidy2000/math/commit/af5ef5b8217589eb9d0ef85aa0bcd1cddab2f539) and two-width periodicity address important special structure. Here an expanded, still finite, **integral** program computes the exact value for every finite shore pair, including near boundaries where replication is not possible.

## Exact marked profiles

Fix a centers A, one to K pages required for every retained edge, and two other independent shores of sizes b,c. Name the a centers and put D=Ka. A vertex on the first large shore has center neighborhood S⊆A. Its profile is the finite vector (d_T) over actual subsets T⊆A, where d_T is its count of physical contacts to vertices of type T. If S∩T is empty or has size>K, then d_T=0. For each i∈S require
```
1 ≤ Σ_(T containing i) d_T ≤ K.
```
Thus all entries are nonnegative integers and the sum is at most D. An empty type is an isolate. The opposite shore has the symmetric profiles indexed by its own type T and contact counts to each S. Use a nonnegative integer variable for the multiplicity of each finite profile. The total first and second multiplicities are b,c, respectively; isolates let one pad.

For each **ordered labelled type pair** (S,T) derive the two degree histograms L_j,R_j (j=0,…,D) from these multiplicities: one side uses exactly its d_T entries, the other its d_S entries. Equal total degree is a necessary constraint. It is not sufficient, because two entitlements could demand parallel copies of the same physical contact.

## Only D−1 ranks of a simple-bipartite test are needed

The [Gale–Ryser criterion](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/combinatorial-properties-of-matrices-of-zeros-and-ones/4BE766CCFDF1704C196AA182C0C5EC88) says every set of k left vertices has total degree at most Σ_j min(k,j) R_j, along with equal totals. For k≥D the right side is the total degree and the inequality is automatic. Thus for every k<D, enumerate the finitely many constant histograms z=(z_0,…,z_D) with Σ z_j=k. Enforce the fixed implication
```
if z_j ≤ L_j for all j, then Σ j z_j ≤ Σ min(k,j) R_j.
```
There are no variables multiplied by each other or unknown ranks. The tests are sufficient: independently realize a simple bipartite graph between each labelled pair of type pools with these prescribed degrees. The sets of physical contacts for different pairs are disjoint. Assigning each vertex its full profile makes all the center-spoke page bounds hold simultaneously. Conversely any legal tripartite graph gives precisely such a certificate.

The exact objective is the sum of the center spokes among both shores plus ∑_{S,T}Σ_j j L_j, counting each BC graph once. Integer variables may aggregate vertices with the same profile; **integrality is on physical multiplicities**, not just total page volume.

## Consequences and a check by hand

The feasible triples (b,c,e) and the maximizing triples are effectively [semilinear](https://www.csa.iisc.ac.in/~deepakd/atc-common/ginsburg-spanier-PJM-1966.pdf): the displayed conditions are Presburger formulas, and “no greater feasible e” adds only quantification and negation. More directly the decision “is the capacity ≥e?” is a fixed finite union of fixed-dimensional integer linear feasibility problems when a,K are held fixed, by expanding the implications. [Lenstra's theorem](https://pubsonline.informs.org/doi/abs/10.1287/moor.8.4.538) therefore gives a bit-polynomial evaluation algorithm for the **value** in log(b+c+1), with constants depending heavily on a,K; a fully listed maximizing graph may be much larger than the bit input. This statement does not claim efficient scaling in the number of centers.

With one center and 1≤b≤c there is an elementary explicit answer:
```
F_K(1,b,c) = b + min(c,Kb) + min(bc,Kb).
```
A BC graph of maximum degree K has at most min(bc,Kb) edges, and at most min(c,Kb) nonisolates on the wide shore. Take the complete graph of contacts if c<K. Otherwise concatenate K consecutive contacts for each left vertex along a cyclic order of the c right vertices; each right degree is floor(Kb/c) or ceil(Kb/c), and exactly min(c,Kb) right vertices are used. The b left vertices all receive their spoke. In particular at b=c=1 the naive contact-mass relaxation gives K+2, but simplicity forces exactly 3 for any K≥1. That discrepancy is exactly what the bounded-rank test detects.

This result handles arbitrary type-label and aspect-ratio combinations *inside one fixed-center chart*. On an unrestricted #600 host the charts, centers and widths are not independent, and this does not supply the global assignments or compare the actual asymptotic extrema.

Finite replay checks 27,448 degree pairs against 74,954 enumerated binary boards and 50 one-center cap cases.
```js
function replay(){
let pairs=0,mats=0;
function profiles(n,D){let out=[];function f(i,last,x){if(i===n){out.push(x);return;} for(let j=0;j<=last;j++)f(i+1,j,x.concat(j));}f(0,D,[]);return out;}
const key=(a,b)=>a.join(",")+"|"+b.join(",");
function cut(a,b){if(a.reduce((x,y)=>x+y,0)!==b.reduce((x,y)=>x+y,0))return false;
 const D=Math.max(...a,...b,0);let s=0;for(let k=1;k<=Math.min(D-1,a.length);k++){s+=a[k-1];if(s>b.reduce((z,v)=>z+Math.min(k,v),0))return false;}return true;
}
for(let n=1;n<=4;n++)for(let m=1;m<=4;m++){
 let S=new Set();
 for(let mask=0;mask<1<<(n*m);mask++){const a=Array(n).fill(0),b=Array(m).fill(0);for(let i=0;i<n;i++)for(let j=0;j<m;j++)if((mask>>(i*m+j))&1){a[i]++;b[j]++;}S.add(key(a.sort((x,y)=>y-x),b.sort((x,y)=>y-x)));mats++;}
 for(const a of profiles(n,m+1))for(const b of profiles(m,n+1)){if(cut(a,b)!==S.has(key(a,b)))throw Error([a,b]);pairs++;}
}
let cap=0;
for(let b=1;b<=4;b++)for(let c=b;c<=4;c++)for(let K=1;K<=5;K++){
 let best=0;for(let mask=0;mask<1<<(b*c);mask++){const r=Array(b).fill(0),s=Array(c).fill(0);let edges=0;for(let i=0;i<b;i++)for(let j=0;j<c;j++)if((mask>>(i*c+j))&1){r[i]++;s[j]++;edges++;}
 if(Math.max(...r,...s)>K)continue;best=Math.max(best,edges+r.filter(Boolean).length+s.filter(Boolean).length);}
 if(best!==b+Math.min(c,K*b)+Math.min(b*c,K*b))throw Error([b,c,K,best]);cap++;
}
return {pairs,mats,cap};
}
console.log(replay());
```
