# Two seam invariants: flat translations and the projective Petersen closure

The [four-translation manuscript](https://github.com/kanicoro0/regular-polygon-four-translations) classifies the square and regular hexagon as the only distinct regular polygons related at equal area by at most four translations, with four necessary in its model: count distinct translation vectors and allow polygonal pieces with several components or holes. This note uses its stated model; it does not rerun the Lean verification. Read alongside our [Mondrian four-way contact example](https://github.com/eliottcassidy2000/math/blob/d66c1a00f9b04bd8777558b1b50aedf2749ff349/research/littlewood-riesel-fivefold-repair-mondrian-rotation-links.md) (edge contacts give a cycle, point contacts give a clique).

## What can be preserved in the plane

For each direction of outward normal u, record total boundary length with normal u minus total with normal −u. This directional imbalance is unchanged by translation and additive under exact polygonal dissection: each interior seam contributes opposite normals once per incident side. All three regular cells tile the plane, but square and regular hexagon have zero imbalance in every direction while an equilateral triangle has three unpaired normals. So an equilateral triangle cannot join their class by **any finite number of translations**, regardless of placement. Vanishing imbalance does not give the four-vector upper bound; that is the source construction.

## What must change upon closing the surface

For a closed cellular surface with face boundaries counted in edge segments, the exact identity is
```
6χ = Σ_vertices (6−2·degree) + Σ_faces (6−boundary length).
```
It follows from the two incidence sums being 2E. At a cubic junction the vertex term is zero; a Mondrian four-way junction contributes −2, so it cannot be silently treated as a cubic one. Uniform regular maps satisfy 1/p+1/q=1/2 when flat (triangle/hexagon duals and the self-dual square), and 1/p+1/q>1/2 for positive Euler characteristic. For p,q≥3 the latter has exactly the five ordered Platonic pairs. This is the curvature dictionary for the plane-to-solid change, not a consequence of the translation bound.

In the cubic pentagon/hexagon case there are twelve units of positive face charge on the sphere and six on the projective plane. Pure pentagons on the projective plane force F=6,E=15,V=10. Where the graph has girth five, every cubic radius-two ball has 1+3+6=10 vertices, so the curvature count exactly closes the Moore ball. In degree two the corresponding ball has 1+2r vertices, realized at every radius by C_(2r+1). The finite cubic witness is the [antipodal dodecahedral quotient, whose skeleton is Petersen](https://sites.lsa.umich.edu/idolga/wp-content/uploads/sites/1334/2024/08/petersen-Dolgachev.pdf). The arithmetic observation 5=2^(2^1)+1 does not cause this closure or settle which Fermat numbers are prime.

## The five-cycle in the actual seam

The dual quotient records the six unoriented axes of the icosahedron. Choose their signs using the usual vectors (0,1,±φ),(1,±φ,0),(±φ,0,1), where φ=(1+√5)/2, and normalize each vector. The frame operator is 2I, by cancellation of cross terms. The Gram matrix is G=I+S/√5, where S has diagonal zero and off-diagonal signs. Hence G²=2G and S²=5I. Flipping a lift changes one row and column sign, but preserves the product around each triangle of K6.

Switch until the distinguished axis has five positive edges. Orthogonality to its row forces every remaining row to have two positive and two negative entries among the other four axes. The five positive-edge links therefore form **one C5**, not just a size-five coincidence. This is a reversible dictionary: a marked pentagonal link specifies all fifteen signs, up to switching of the lifts. A triangle lifts to icosahedral faces precisely when its three signs multiply to +1: its three lift signs can then be made pairwise positive, so every lifted pair is an icosahedral edge. Each edge lies in two such triangles by S²=5I. The ten balanced triples, adjacent when sharing an edge, give the Petersen graph; the explicit replay checks its full radius-two Moore law. There are 60 permutations preserving the balanced-triple seam and 60 exchanging it with the complementary triples. This is a signed complete-graph register (`15` raw binary edge marks, five removable switch bits), not an ordinary tournament invariant without a choice of labeling convention.

The graph conjugate obtained by changing all seam signs does not remove the projective obstruction: the face signs change, rather than merely relabeling lifts locally. This is why the seam has to be retained, just as the original Mondrian contact example had to retain whether a junction was edge or point contact.

```js
function check(){let all=[];const S=(i,j)=>i===j?0:i===0||j===0||[1,4].includes(Math.abs(i-j))?1:-1;
for(let i=0;i<6;i++)for(let j=0;j<6;j++)if(Array.from({length:6},(_,k)=>S(i,k)*S(k,j)).reduce((a,b)=>a+b,0)!==5*(i===j))throw Error("conference");
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++)all.push({t:[i,j,k],sign:S(i,j)*S(j,k)*S(k,i)});
const T=all.filter(t=>t.sign===1).map(t=>t.t), U=all.filter(t=>t.sign===-1).map(t=>t.t);
const dual=T.map((a,i)=>T.map((b,j)=>j!==i&&a.filter(x=>b.includes(x)).length===2?j:-1).filter(j=>j>=0));
if(T.length!==10||dual.some(a=>a.length!==3))throw Error("degree");
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(dual[i].filter(k=>dual[j].includes(k)).length!==Number(!dual[i].includes(j)))throw Error("not Moore");
const permutations=a=>a.length?a.flatMap((v,i)=>permutations(a.filter((x,j)=>i!==j)).map(w=>[v,...w])):[[]];
let preserve=0,exchange=0;
for(const p of permutations([0,1,2,3,4,5])){const signs=T.map(([a,b,c])=>S(p[a],p[b])*S(p[b],p[c])*S(p[c],p[a]));
if(signs.every(s=>s===1))preserve++;if(signs.every(s=>s===-1))exchange++;}
return {T,U,dual,preserve,exchange};}
console.log(check());
```
