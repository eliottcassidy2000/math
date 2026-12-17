# The Petersen 4/3 stretch is a boundary term in a marked matrix product

The exact *minimax* result here concerns the [recursive coarse Petersen register](https://github.com/eliottcassidy2000/math/blob/a6fc5ffa20070a183f808d0415a5d180eeb03f79/research/golden-geodesic-petersen-linear-stretch-all-depths.md), not the fine spherical write. Its published all-depth schedule uses two named choices for which of the three nonzero port patterns is charged. The 63-word certificate is in fact **an equality on every closed word**. On an open nonbacktracking walk its defect is an endpoint difference in a three-position collar. The proof works for a wider cubic family and turns the connection to the binary-matrix/two-tiling model into an exact identity.

## The two charge lists encode an oriented 2-factor

Let G be a cubic graph with a named perfect matching M. Orient each cycle in the 2-factor G−M. Label the three *outbound* incidences at each vertex by d:
- 0 for the outgoing direction of the oriented 2-factor;
- 1 for its matching edge;
- 2 for the incoming direction of the 2-factor, viewed as an outbound incidence.

Thus d(u,v)+d(v,u)=2 on every edge. Charge the pattern that **omits** label 0 at the first round, and the pattern that omits label 1 at the persistent rank-two port in every later round. In the lexicographic Petersen chart this gives exactly the two published lists, not a reselection per input. The other ports have at most one live bit and can be extended linearly with shortest lifts, as in the original register result. At a degree-two vertex the even local pattern already has dimension one: the only nonzero pattern can always be sent to a short lift, with no choice among three states.

For a nonbacktracking turn u→v→w let b be the label of the unused incidence at v. Its *excess relative to the all-depth budget* is
```
e(u,v,w) = 2·[b=0] + [b=1] − 1
         = 1−b
         = d(v,w)−d(u,v).
```
The last step uses labels 0,1,2 exactly once at a junction and the reversal rule above. Therefore every closed walk has total excess zero, including repeated walks: for any binary cycle word x, `2 C₁(x)+C₂(x)=|x|`. Here C₁ and C₂ count omitted labels 0 and 1. Every open path has excess between −2 and 2, independent of its length. This is an exact collar bound: the only outstanding charge lies at the two marked ends.

The [persistent-port weight recurrence](https://github.com/eliottcassidy2000/math/blob/a6fc5ffa20070a183f808d0415a5d180eeb03f79/research/golden-geodesic-petersen-linear-stretch-all-depths.md) now gives this schedule's exact individual stretch at depth r:
```
cost(x)/(3^r |x|) = 4/3 − C₂(x)/(3^r |x|).
```
In particular there is no multiplication of 4/3 losses. A matching-alternating cycle has C₂=0, hence attains 4/3 for this schedule at every depth. Such a cycle exists whenever there are two different perfect matchings, by taking a component of their symmetric difference. On Petersen the earlier nonlocal lower bound proves this is also the unrestricted linear optimum. On general cubic inputs the construction gives an upper bound of 4/3; it does not claim a universal minimax lower bound. The ratio is normalized by a specified word's pointwise minimum, rather than by the number of new vertices.

## A binary square matrix, two ordered tilings, and a marked contraction

Index a binary square matrix B by the directed edges of G. Its nonzero cells are nonbacktracking turns. It has zero diagonal; fix an ordering of its state labels. The [matrix–tiling dictionary](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-5041-matrix-tiling-pair-dictionary.md) makes its upper and lower halves two marked tournament tilings, not two unmarked tournament classes. In particular B itself is not a tournament adjacency; opposite cells need not be complements. Over the Laurent polynomial ring replace each 1 by z to the power e of that turn and call the result B(z). Then, for `D=diag(z^d)`,
```
B(z)=D⁻¹BD,         B(z)^m=D⁻¹B^mD.
```
All intermediate phase factors cancel at a matching seam. Every contribution to a named product cell has the same monomial, determined by its two endpoints, while the integer coefficient counts walks. You can specialize to binary parity after the contraction, but an even walk count then vanishes; it does not show that the support was empty.

An unmarked middle alignment is not benign. Insert an unknown permutation P in a product of two marked blocks. The middle factor becomes D P D⁻¹, rather than P, and its monomial records the phase jump at each reidentified state. These are equal as Laurent matrices **iff** P preserves the marked three phase classes. Individual outer products may cancel or be blind to the mismatch; the criterion is for the seam factor itself or for comparing universally over arbitrary outside matrices. This is the exact dynamic counterpart of the earlier [forgotten-middle-seam polytope](https://github.com/eliottcassidy2000/math/blob/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63/research/lagrange_tournament_tiling_alignment_tensor_polytope_20261212.md). The 30-state Petersen example preserves a two-bit port in a named 30×30 two-tiling chart; neither one unmarked tiling nor just its row sums supplies the diagonal D.

## Where the numerical parallels stop

- **Degree 2 versus 3.** Among diameter-two Moore graphs the classical comparison is [pentagon versus Petersen](https://www.mathpuzzle.com/MAA/29-HoffmanSingleton/Venn%20Diagrams/ibmrd0405H.pdf). The pentagon's degree-two local even space is a line and incurs stretch 1 under this local lifting mechanism. The Petersen jump is to a rank-two junction. Its girth-five cycles and the span of pentagons avoiding a vertex enter the *lower bound*, not the collar's telescoping identity. The identity already works on a cubic graph with a matching whether or not it has Moore diameter.
- **Collars.** The Laurent diagonal is a multiplicative form of carrying a boundary coordinate through the interior. In the [quartic sampling collar](https://github.com/eliottcassidy2000/math/blob/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63/05-knowledge/results/rh_quartic_sampling_hinge_matrix_20261208.md), the displacement and kick matrices instead leave a noncommuting mixed term; their 4/3 sufficient dilation is not this chain cost. The common lesson is to check whether a named middle state cancels, rather than count contacts or multiply local bounds.
- **The matrix-multiplication 9/4.** The [archive's exact growth lemma](https://github.com/eliottcassidy2000/math/blob/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63/01-canon/theorems/THM-4568-the-nine-fourths-growth-lemma-is-exactly-sharp.md) interprets the [polynomial-packing argument](https://github.com/openai/math/tree/main/preprints/Matrix-Multiplication-Nine-Fourths-October-2-2026) via shifted tripling and a profile growing as the **power** a^(4/3). Our 4/3 is a bounded **ratio**, and our proof is diagonal conjugation, not a rank or complexity improvement. The [older 9/4 matrix-contact calculation](https://github.com/eliottcassidy2000/math/blob/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63/05-knowledge/results/growing_abc_prime_repair_20261203/MATRIX.md) gives yet another quantity, squared free-to-forced odds. The two-tiling contraction above is the literal matrix connection.

## Replay

This verifies all 60 marked turn identities and 63 Petersen nonzero cycle words, and checks formal endpoint monomials for all 30 states through eight matrix steps. The proof is independent of these bounds.

```js
const V=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)V.push((1<<a)|(1<<b));
const N=V.map(v=>V.flatMap((w,j)=>(v&w)?[]:[j]));
const h1=[0,0,1,0,2,2,0,1,1,0],h2=[1,2,0,1,0,1,2,2,0,1];
const d=(v,u)=>{const i=N[v].indexOf(u);return i===h1[v]?0:i===h2[v]?1:2;};
const arcs=N.flatMap((L,u)=>L.map(v=>[u,v]));
const I=new Map(arcs.map((s,i)=>[s.join(),i]));
const transitions=arcs.map(([u,v])=>N[v].filter(w=>w!==u).map(w=>{
 const j=N[v].findIndex(y=>y!==u&&y!==w),e=2*+(j===h1[v])+ +(j===h2[v])-1;
 if(d(v,w)-d(u,v)!==e||d(u,v)+d(v,u)!==2)throw Error("gauge");
 return [I.get([v,w].join()),e];
}));
function weights(G,start){
 let W=Array.from({length:arcs.length},()=>new Map());W[start].set(0,1n);
 for(let n=0;n<8;n++){
  const J=Array.from({length:arcs.length},()=>new Map());
  for(let i=0;i<W.length;i++)for(const [j,e] of G[i])for(const [key,c] of W[i])
   J[j].set(key+e,(J[j].get(key+e)||0n)+c);
  W=J;
  const [s,t]=arcs[start];
  for(let j=0;j<W.length;j++){const [u,v]=arcs[j];if([...W[j].keys()].some(q=>q!==d(u,v)-d(s,t)))throw Error("path collar");}
 }return W;
}
for(let k=0;k<arcs.length;k++)weights(transitions,k);
const E=arcs.filter(([u,v])=>u<v);
let checked=0;
for(let mask=1;mask<1<<E.length;mask++){
 const P=N.map(()=>[]);
 for(let i=0;i<E.length;i++)if(mask>>i&1){const [u,v]=E[i];P[u].push(v);P[v].push(u);}
 if(P.some(p=>p.length%2))continue;
 let n=0,c1=0,c2=0;
 for(let v=0;v<P.length;v++)if(P[v].length){
  n++;const j=N[v].findIndex(w=>!P[v].includes(w));
  c1+=+(j===h1[v]);c2+=+(j===h2[v]);
 }
 if(2*c1+c2!==n)throw Error("closed budget");checked++;
}
if(checked!==63)throw Error(checked);
```
