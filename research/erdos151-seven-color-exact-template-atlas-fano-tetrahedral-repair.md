# Erdős #151: exact seven-color template atlas, the Fano hole, and tetrahedral repair

2026-12-22. **Proved in the stated selector class by a complete finite certificate.** Extends [Heraclitus's six-color screen](https://github.com/eliottcassidy2000/math/blob/e0220cda5858512181ba794c2e5ad369958f50e3/05-knowledge/results/heraclitus_erdos151_degree_six_four_page_fans_and_six_color_screen_20261212.md). Not a proof of unrestricted Erdős #151.

## Exact theorem

Take any proper coloring of a finite simple graph G with seven named colors (unused colors allowed). Let M be the subset of the 35 triples of distinct colors which do NOT occur as the colors of a triangle of G. A uniform edge selector, whose red/blue choices depend only on the unordered color pair, avoids all monochromatic triangles iff M contains a relabelled copy of at least one of the following 14 hypergraphs. These are the inclusion-minimal feasible missing-triple banks, not just banks minimizing their total cardinality.

| Size | Missing triples on labels 0,…,6 | Red-edge bitmask | Labelled orbit size |
|---:|---|---:|---:|
| 4 | 012, 234, 356, 456 | 48824 | 630 |
| 4 | 012, 124, 356, 456 | 61112 | 630 |
| 4 | 035, 124, 236, 456 | 111988 | 1260 |
| 5 | 012, 345, 346, 356, 456 | 15796 | 35 |
| 5 | 034, 234, 256, 356, 456 | 40572 | 1260 |
| 5 | 123, 145, 246, 356, 456 | 44280 | 840 |
| 5 | 034, 135, 246, 356, 456 | 44412 | 2520 |
| 5 | 123, 134, 246, 356, 456 | 44536 | 5040 |
| 5 | 016, 134, 234, 356, 456 | 48561 | 2520 |
| 6 | 134, 256, 345, 346, 356, 456 | 7804 | 630 |
| 6 | 024, 256, 345, 346, 356, 456 | 7866 | 2520 |
| 6 | 013, 016, 345, 346, 356, 456 | 15797 | 630 |
| 6 | 034, 134, 236, 246, 356, 456 | 42492 | 630 |
| 7 | 245, 246, 256, 345, 346, 356, 456 | 3964 | 210 |

The exact labelled counts by size are 2520, 12215, 4410, 210, respectively: 19,355 minimal banks in 14 orbits. In particular exactly three four-hole shapes work. The single-vertex deletion screen (every six-color restriction has at least two missing triples) is necessary but not sufficient. The four-hole tetrahedral bank below passes every one of those seven tests and still fails the uniform selector.

For any of the 14 certified templates, put red on corresponding actual edges. Also put red on every edge lying in no triangle, regardless of its template color; this cannot create a red triangle. The resulting spanning subgraph F is triangle-free, and every nontrivial maximal clique of G contains a red edge (size 2 is an edge in no triangle; larger cliques contain triangles and every triangle has a red edge). An independent set of F of size at least H(n) is therefore disjoint from at least one vertex of every maximal clique, equivalently contains none of them. Its complement is a clique transversal of size at most n−H(n). This works even when G has K4's and higher cliques. It is a sufficient class of the [formal conjecture](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/151.lean), not a characterization of graphs satisfying #151.

## Paley, Fano, and tetrahedral repairs

Let Fano's seven lines be {i,i+1,i+3} mod 7; the complementary Fano plane has lines {i,i+2,i+3}. Their disjoint union is literally the 14 directed-cycle vertex triples of Paley(7) (QR={1,2,4}); directly inspect the three differences on each triple. This is the precise form of the March [Paley 2-design session](https://github.com/eliottcassidy2000/math/commit/93bc4e28126504e70c6f9ca4f5d069708016446b), not two orientations of a single triple.

* Missing just one Fano plane (7 triples) contains **no** feasible bank. Missing the union contains exactly 63 four-hole and 98 five-hole minimal banks, and none of size 6 or 7. Any one of the 28 nonline triples added to the single Fano plane repairs it: the resulting 8-hole mask contains precisely three minimal four-hole banks and one five-hole bank. For Fano+012, mask 355768 is a literal witness. The action of GL(3,2) is transitive on nonline triples (they are unordered bases), explaining why a single extra nonline has a universal shape.
* Index the six edges of a tetrahedron by 0,…,5, with vertex stars 012,034,135,245. Include a fresh seventh color 6. These four stars are precisely the [minimum unread Gilbreath torsion mask](https://github.com/eliottcassidy2000/math/blob/e0220cda5858512181ba794c2e5ad369958f50e3/research/heraclitus-gilbreath-four-read-tetrahedral-torsion-classification.md). They are NOT a selector bank, although each deletion of one color leaves at least two holes. There are exactly 16 single-triple repairs among the other 31 triples: the four triangular face cycles of the tetrahedron (complements of its stars), and the twelve triples formed by the new color 6 together with an incident pair of tetrahedral edges. The other 12 old triples and three opposite-edge/new-color triples fail. Each allowed repair supplies exactly one inclusion-minimal bank. Face repair 013 yields mask 408880, new-color seam 016 yields mask 408881. So the gluing obstruction distinguishes a star, its dual face, and whether two named edges meet.

These are structural tests on missing **color types** rather than claims that a particular seven-color graph cannot be colored by other edge selectors. This is also the distinction from Neményi's actual triangle-incidence/Hall compiler: a failing abstract template can still have a valid nonuniform selector. The complementary Fano result does not identify the combinatorial Ramsey property with the Gilbreath torsion.

## Certificate and proof

A template is a 2-coloring of the 21 edges of K7. For one template let B be its set of monochromatic color triples. It works exactly when B⊆M. Global edge-color reversal preserves B, so enumerate the 2^20 colorings with bit 20 fixed zero; this is exhaustive. For each of the 14 rows above the integer mask is a literal witness, on pairs in lexicographic order starting with 01 at bit 0. Expand each row under all 5040 permutations of seven labels, removing duplicates within an orbit. Check all resulting banks of different sizes for inclusion. Check every one of the 1,048,576 templates has a monochromatic set containing at least one of these banks. These checks prove both necessity and sufficiency and establish inclusion-minimality; in particular no minimum bank with eight or more triples was missed by a size cutoff. Goodman counting independently gives |B|≥4, because twice the nonmonochromatic count is sum d_red(v)(6−d_red(v)) ≤63. The exact table refines that integer count by incidence.

Reproducible certificate (JavaScript, exact integer bit masks with non-bitwise powers for the 35-triple bank, all within 2^53; no solver, randomness, or floating numerical comparison):

```js
const E=[],T=[];
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)E.push([i,j]);
const ei=(i,j)=>E.findIndex(e=>e[0]===i&&e[1]===j);
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++)
 T.push({t:[i,j,k].join(''),m:(1<<ei(i,j))|(1<<ei(i,k))|(1<<ei(j,k))});
const I=new Map(T.map((x,i)=>[x.t,i]));
const rows=[[["012","234","356","456"],48824,630],[["012","124","356","456"],61112,630],[["035","124","236","456"],111988,1260],[["012","345","346","356","456"],15796,35],[["034","234","256","356","456"],40572,1260],[["123","145","246","356","456"],44280,840],[["034","135","246","356","456"],44412,2520],[["123","134","246","356","456"],44536,5040],[["016","134","234","356","456"],48561,2520],[["134","256","345","346","356","456"],7804,630],[["024","256","345","346","356","456"],7866,2520],[["013","016","345","346","356","456"],15797,630],[["034","134","236","246","356","456"],42492,630],[["245","246","256","345","346","356","456"],3964,210]];
const ps=[];function perms(p){if(p.length===7){ps.push(p);return}for(let v=0;v<7;v++)if(!p.includes(v))perms([...p,v])}perms([]);
const B=Array.from({length:8},()=>new Set);
function mono(mask){let a=[];for(let i=0;i<35;i++){let x=mask&T[i].m;if(!x||x===T[i].m)a.push(i)}return a}
const enc=a=>a.reduce((z,i)=>z+2**i,0);
const decode=m=>T.map((_,i)=>i).filter(i=>Math.floor(m/2**i)%2);
function must(y){if(!y)throw Error('failed')}
for(let [tt,w,sz] of rows){
 const a=tt.map(t=>I.get(t));must(enc(mono(w))===enc(a));
 let orbit=new Set();
 for(let p of ps){let b=tt.map(t=>I.get([...t].map(v=>p[+v]).sort().join('')));orbit.add(enc(b))}
 must(orbit.size===sz); for(let v of orbit){must(!B[a.length].has(v));B[a.length].add(v)}
}
function has(a,k,b){if(!b.size||k>a.length)return false;
 function go(i,l,s){if(!l)return b.has(s);for(let j=i;j<=a.length-l;j++)if(go(j+1,l-1,s+2**a[j]))return true;return false}return go(0,k,0)}
for(let k=4;k<=7;k++)for(let v of B[k])for(let j=4;j<k;j++)must(!has(decode(v),j,B[j]));
for(let w=0;w<2**20;w++){let a=mono(w),ok=false;for(let k=4;k<=7;k++)if(has(a,k,B[k])){ok=true;break}must(ok)}
must(B[4].size===2520&&B[5].size===12215&&B[6].size===4410&&B[7].size===210);
function count(a){return [4,5,6,7].map(k=>{let n=0;function go(i,l,s){if(!l){if(B[k].has(s))n++;return}for(let j=i;j<=a.length-l;j++)go(j+1,l-1,s+2**a[j])}go(0,k,0);return n})}
const ids=tt=>tt.map(t=>I.get(t)).sort((a,b)=>a-b);
const F=ids(Array.from({length:7},(_,i)=>[i,(i+1)%7,(i+3)%7].sort().join('')));
const G=ids(Array.from({length:7},(_,i)=>[i,(i+2)%7,(i+3)%7].sort().join('')));
const tet=ids(['012','034','135','245']);
must(count(F).join()==='0,0,0,0');must(count([...F,...G].sort((a,b)=>a-b)).join()==='63,98,0,0');
for(let i=0;i<35;i++)if(!F.includes(i))must(count([...F,i].sort((a,b)=>a-b)).join()==='3,1,0,0');
must(count(tet).join()==='0,0,0,0');let repair=[0,0];
for(let i=0;i<35;i++)if(!tet.includes(i)&&count([...tet,i].sort((a,b)=>a-b)).some(Boolean))repair[T[i].t.includes('6')?1:0]++;
must(repair.join()==='4,12');console.log('all 1048576 complement-normalized templates covered, 19355 minimal masks, 14 orbits; Fano and tetrahedron checks passed');

```

## Archive cross-splice and next gate

* [March Paley P7 2-design](https://github.com/eliottcassidy2000/math/commit/93bc4e28126504e70c6f9ca4f5d069708016446b): the two actual Fano systems are now opposite sides of a precise selector failure/repair comparison.
* [Tetrahedral four-read torsion](https://github.com/eliottcassidy2000/math/blob/e0220cda5858512181ba794c2e5ad369958f50e3/research/heraclitus-gilbreath-four-read-tetrahedral-torsion-classification.md): same four stars, different predicate; exactly the face-cycle or incident-edge seam repairs the seven-color selector.
* [October clique-palette joint ports and unequal-demand Paley substitution](https://github.com/eliottcassidy2000/math/blob/e0220cda5858512181ba794c2e5ad369958f50e3/05-knowledge/results/clique_palette_joint_ports_20261030/RECOVERY.md): keeping named triples instead of clique size is the relevant interface. The finite colour bank can be evaluated exactly before any graph-level recursion.

The intended next test beyond uniform templates is to repair a Fano-shadow missing mask through vertex-dependent choices while retaining the actual edge/triangle incidence. In the presence of a forbidden uniform projection, the Hall kernel or actual triangle-free-subgraph certificate may still suffice. No claim that every graph has a seven-coloring or such a selector, and no proof of the full bound.
