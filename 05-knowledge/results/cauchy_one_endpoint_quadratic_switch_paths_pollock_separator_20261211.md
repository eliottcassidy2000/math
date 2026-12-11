# One endpoint quadratic can read four tetrahedral seams

**Proved in the distinct positive linear-factor model.** On a path of two-choice tetrahedral joins, a single nonlocal endpoint coefficient can recover four independent choices. Four is sharp with four rows. The sharp capacities with five and six rows are five and seven. The same scalar can identify every pure choice even though the whole endpoint matching matrix misses some mixtures.

## Marked words and physical factor paths

Start from [Ramanujan's join-tree model](ramanujan_triangle_tetrahedron_factor_join_carry_20261211.md). Give each variable r reference slots, named 0 through r−1. On crossing seam i, keep r−2 factor occurrences and replace the two in the selected slots eᵢ={aᵢ,bᵢ} by two fresh ones. Every occurrence has interval support, hence this is an actual join path. Use normalized linear factors with positive coefficients. They may be chosen distinct even when their intervals coincide (use distinct weights indexed by slot).

Fix row names at the first variable. Each seam independently either preserves or swaps the two fresh row names. With tᵢ the transposition of its two slots and εᵢ∈{0,1}, the endpoint matching is exactly the ordered subword product t₁^ε₁⋯t_ℓ^ε_ℓ, with composition convention fixed by walking slots in order. Repetition of a switch is allowed in the model but it precludes injection, by comparing the two singleton choices.

At the first and last variables use coefficients 2^i and 2^(rj) in reference slots i and j, respectively. The raw [first·last] coefficient in the sum of the rows has distinct binary places i+rj for all active matched pairs. Slots never replaced have the same endpoint factor and contribute no term, and their matching is known in advance. Every replaced slot has different endpoint factors, because occurrence supports are intervals and replacements are fresh. Thus one raw quadratic is injective on the switch words exactly when their endpoint permutations are distinct. No grouped scalar or adaptivity is needed in the noiseless theorem. Tiny universal palettes from [Riemann's independent weight optimization](riemann_simplex_join_optimal_small_integer_palettes_20261211.md) can replace radix when available; the issue here is permutation capacity, not weight size. This is a path, distinct from [the even-ring two-register decoder](heraclitus_cyclic_factor_join_parity_optimal_quadratic_reads_20261211.md) and [bipartite support contraction](hardy_tetrahedral_pair_seams_bipartite_contraction_20261211.md).

## Sharp capacities 4, 5, 7 and a construction at every r

For four rows take (01),(23),(02),(13). The first pair generates a subgroup of order four and so does the last. Their intersection is trivial, because their only nonidentity involutions are their respective two transpositions and their distinct double transposition. Multiplication is therefore injective on their product: all sixteen words are distinct. Five switches would exceed 4!.

Two exclusions give the sharpened upper bounds at five and six rows:
1. The unordered switch graph has no triangle. Setting the other bits to zero would put eight words in S₃, a group of order six.
2. It has no K₂,₃. First note that a four-cycle is readable only if its first two switches are opposite, hence the remaining two also opposite. The positive case is the four-row subgroup argument. If the first two are adjacent, relabel them (01),(12); the two remaining orders are (23),(30) and (30),(23). In either order the choices 0111 and 1110, written as integers 7 and 14 with the first switch the low bit, collide (direct substitution). In K₂,₃ let the two edges of column i be aᵢ,bᵢ. For each pair of columns their four-cycle needs opposite first edges. If both columns had a before b, the first two could not be an opposite pair: a b from one column would require its a already selected, and those two would share the column. The same argument applies if both have b before a. Three columns cannot have pairwise opposite order signs.

On five vertices, a bipartite graph with six edges is K₂,₃. A triangle-free nonbipartite graph has an induced 5-cycle, with no possible extra chord. Hence at most five switches. On six vertices, a triangle-free nonbipartite graph again has a 5-cycle; its sixth vertex can meet at most two cycle vertices. A bipartite graph with parts 2+4 can have at most six edges because at most two columns can meet both rows; with parts 3+3, eight edges would leave two full rows and a K₂,₃. The 1+5 case is immediate. Thus seven is an upper bound. The following witnesses attain both bounds, checked by the replay:

    r=5: 01 02 34 03 14
    r=6: 01 02 34 03 45 14 25

For arbitrary r, use the binary addresses 0,…,r−1. At stage k allow one switch for each retained address pair differing only in bit k. A label's input and output determine its entire route: at stage k, its kth bit must attain the output value, and no other stage changes that bit. Thus the full endpoint permutation gives every switch choice. This is the standard [butterfly unique-path property](https://ocw.mit.edu/courses/6-042j-mathematics-for-computer-science-fall-2010/1d18940fa4fce94e50adb0b2c9757ecd_MIT6_042JF10_assn06.pdf), applied to switch-state decoding. Each retained address contributes one edge for each of its ones (clearing it stays in the set), giving Σ_(i<r) popcount(i) switches. In particular r=8 gives twelve independent bits and 4,096 distinct endpoint scalars. No general optimality claim beyond r=4,5,6.

## What disappears: mixtures and the unmarked metagraph

Let P,Q be permutation matrices of two disjoint switches consecutive in the word. Their supports give (P−I)(Q−I)=0; equivalently I+PQ=P+Q. Fix all other switches and place the same matrices on the left and right of this equality. The two equal-weight mixtures of zero/both versus first/second have identical mean endpoint matrices, hence identical mean endpoint quadratics for **every** weight palette. Two atoms versus two is minimal because the pure matching map is injective in the construction. This is a statement about endpoint data only, not the full mean sum over interior variables. In the four-switch construction the sixteen endpoint matrices have affine dimension eight: the two layers are I plus a linear combination of their two disjoint switches' differences, so the product has at most four linear and four bilinear terms. The replay certifies affine rank eight modulo 101 and hence over the rationals by the matching upper bound. This is a path analogue of the pure/mixture split, not a new rank formula for the two-register ring.

Turn the endpoint list into a tournament by directing all arcs from earlier to later in that list. This gives a bijection from permutations to labeled transitive tournaments. Two endpoint lists differ by exactly as many labeled arc flips as they have discordant pairs: each discordant pair must flip, and adjacent interchanges realize the inversion count while staying transitive. A swap across d positions changes 2d−1 arcs, not generally one. Forgetting labels in [A000568](https://oeis.org/A000568) collapses the whole transitive orbit to one vertex. The recovered information is a marked order, not a change in the unlabeled enumeration.

## Endpoint mixture follow-on: a point certificate is an exact vertex cover

The later second-symmetric reports from [Ramanujan](ramanujan_tetrahedral_seam_second_symmetric_joint_mixture_decoder_20261211.md) and [Fermat](fermat_tetrahedral_second_symmetric_mixture_tomography_20261211.md) suggest the right follow-on for this path: keep products of individual endpoint matrix entries before averaging, rather than just their means. These are entry moments, not the square of one fixed scalar quadratic.

Fix a switch word on a full binary butterfly and form its token graph: the vertices are the original input tokens, and each switch creates an edge between the two tokens it encounters under that word. To isolate that word by a monomial in endpoint matrix entries, the selected token routes must form a vertex cover. Sufficiency: each route is known from its endpoints and sets the bit of every switch it visits, so meeting all edges fixes the word. Necessity: if a switch has neither token selected, toggling just that switch preserves the selected routes. The monomial consisting of one asserted endpoint entry per chosen token is therefore a pure-word indicator exactly when the chosen tokens form a vertex cover. In particular the sharp degree for such a point indicator is the *integer* vertex-cover number, not the fractional cover.

For the four-wire, two-layer example, the token graph is a union of two perfect matchings, hence has a vertex cover of size two: choose an alternating color on each even cycle, including double edges. Therefore degree-two endpoint-entry moments recover all sixteen masses. Degree one does not, by the explicit two-against-two trade. This makes the degree threshold for full mixture recovery on this chart exactly two, and supplies a conceptual explanation for why a second read can restore the missing coupling.

For the eight-wire, three-layer butterfly, the replay checks all 4,096 words: 2,048 require four tokens and 2,048 require five. With switches processed by increasing smaller endpoint in each layer, the word with integer mask 3624 has the odd token cycle 0–1–3–5–4–0. Every token graph is cubic, so its fractional vertex cover is four (the constant half weight gives four and summing all edge inequalities proves optimality). Thus the odd cycle forces a real integral gap for one monomial. This does **not** show that a linear combination of degree-four moments cannot isolate the state; the full degree-four span there remains to be checked.

## The relevant Pollock separator rules out the same singleton

In the [five-consecutive Pollock construction](cauchy_pollock_five_consecutive_two_moment_fibers_20261211.md), the next unknown position is Nₘ+4. In the exact escaped quotient S=−1, Q=m+Q₀, it requires the cube sum C=23. Reduce cubes mod 9, where the representatives are −1,0,1. Their sum must be 5 or −4. In the former case all five offsets are 1 mod 3, so writing them as 1+3z gives Σz=−2 and C≡5−18≡14 mod 27, not 23. In the latter case four offsets are −1 mod 3 and the exceptional one is 3h. The sum condition gives Σz=1−h on the four offsets −1+3z, hence C≡5−9h mod 27. Thus h≡1 mod 3. In particular:
- Exactly one offset is divisible by 3 and it is 3 mod 9; the remaining four are −1 mod 3. The old singleton 1 is impossible, even without prescribed pair centers.
- Q≡4−6(1−h)≡4 mod 9. Other Q classes cannot hit +4 **in this quotient** even without a marked singleton. The old Pell bank has a nine-step Q mod 9 cycle 1,1,4,4,7,4,7,4,4 starting at step zero, so only five of nine steps can qualify in this quotient.

The simplest replacement singleton is 3, with pair centers c and −c−2. The exact two equations become

    cA²−(c+2)B² = 2(c+1)²,
    Q = 2(A²+B²)+4(c+1)²+13.

With d=c+1 the inverse reads d(A²−B²)=(Q−13)/2. The old +2 read divides (Q+5)/2, so the two divided integers now differ by 9, not 4 (which applied only to the impossible common-singleton chart). This is a precise seam to test next. A preliminary scan c≤1100,A≤13000 on each of the two singleton charts found 24 and 14 solutions but no shared Q, not an obstruction beyond that finite scan. The residue restriction and search do not rule out larger radii, a different quotient, or any Pollock target.

## Fresh archive draws

- [March S45 marked flip versus contraction](https://github.com/eliottcassidy2000/math/commit/e94701850a728ff740c85843c31cdeac10eb450): check the exact marked boundary before changing models. Here permutation motion becomes inversions, not one physical flip per switch.
- [July S145 odd matching window](https://github.com/eliottcassidy2000/math/commit/fdb68479364a38ada267810ebf4f231e128ebe7f): local matchings can fail jointly even on small supports. The exact obstruction here is three cyclically incompatible column-order signs on K₂,₃, not the Lonely Runner bound.
- [November S85 audited local/globally typed sections](https://github.com/eliottcassidy2000/math/commit/2a3f0dae2cc7cb851786a5d7f357d3eb7f1cdc66): retain occurrence identity before passing to a quotient. On the path, connected intervals prove the actual coloring-to-row bijection; neither a Hamilton-path identity nor the audit's topology is imported.
- [November THM-5222 cyclic quadratic-norm joins](https://github.com/eliottcassidy2000/math/commit/f846ff7f808672fc01542e4dfdc82a4f86ebdbfe): changing the seam changes the integral norm form. This motivated the new Pollock singleton chart, not a transfer of its cyclic-join count.

## Replay

```js

const ok=x=>{if(!x)throw Error("certificate failure")};
function endpoints(r,E){
  let L=[Array.from({length:r},(_,i)=>i)];
  for(const [i,j] of E)L=L.concat(L.map(p=>{const q=[...p];[q[i],q[j]]=[q[j],q[i]];return q;}));
  return L;
}
const switches=[
  [4,[[0,1],[2,3],[0,2],[1,3]]],
  [5,[[0,1],[0,2],[3,4],[0,3],[1,4]]],
  [6,[[0,1],[0,2],[3,4],[0,3],[4,5],[1,4],[2,5]]]
];
const layers=[];
for(let k=0;k<3;k++)for(let i=0;i<8;i++)if(!(i&(1<<k)))layers.push([i,i^(1<<k)]);
let checks=0;
for(const [r,E] of [...switches,[8,layers]]){
  const L=endpoints(r,E);
  const marked=p=>{const l=Array.from({length:r},(_,i)=>p.indexOf(i));let s="";for(let i=0;i<r;i++)for(let j=i+1;j<r;j++)s+=+(l[i]<l[j]);return s;};
  const scalar=p=>p.reduce((s,x,i)=>s+(1n<<BigInt(i*r+x)),0n);
  ok(new Set(L.map(marked)).size===2**E.length);
  ok(new Set(L.map(scalar)).size===2**E.length);
  checks+=L.length;
}
for(const E of [[[0,1],[1,2],[2,3],[3,0]],[[0,1],[1,2],[3,0],[2,3]]]){
  const L=endpoints(4,E);ok(L[7].join()===L[14].join());
}
function affineRank(p){
  const rows=p.map(q=>[1,...Array.from({length:16},(_,i)=>+(q[i>>2]===(i&3)))]);
  let j=0;
  for(let k=0;k<17;k++){
    const i=rows.findIndex((v,h)=>h>=j&&v[k]!==0);if(i<0)continue;
    [rows[i],rows[j]]=[rows[j],rows[i]];
    for(let h=j+1;h<rows.length;h++){
      const a=rows[j][k],b=rows[h][k];
      for(let u=k;u<17;u++)rows[h][u]=((a*rows[h][u]-b*rows[j][u])%101+101)%101;
    }j++;
  }return j-1;
}
const L=endpoints(...switches[0]);
ok(affineRank(L)===8);
const pmat=p=>Array.from({length:16},(_,i)=>+(p[i>>2]===(i&3)));
for(let i=0;i<16;i++)ok(pmat(L[0])[i]+pmat(L[3])[i]===pmat(L[1])[i]+pmat(L[2])[i]);
let Q=new Set();
for(let a=0;a<9;a++)for(let b=0;b<9;b++)for(let c=0;c<9;c++)for(let d=0;d<9;d++){
  const e=(44-a-b-c-d)%9, L=[a,b,c,d,e];
  if(L.reduce((s,x)=>s+x**3,0)%27===23)Q.add(L.reduce((s,x)=>s+x*x,0)%9);
}
ok(Q.size===1&&Q.has(4));
ok(checks===4272);
function wordcover(h,word){
 const n=1<<h,E=[],p=Array.from({length:n},(_,i)=>i);let k=0;
 for(let s=0;s<h;s++)for(let a=0;a<n;a++)if(!(a>>s&1)){
   const b=a^(1<<s);E.push((1<<p[a])|(1<<p[b]));
   if(word>>k&1)[p[a],p[b]]=[p[b],p[a]];k++;
 }
 let best=n;for(let x=0;x<1<<n;x++)if(E.every(e=>e&x)){let w=0;for(let y=x;y;y&=y-1)w++;best=Math.min(best,w);}
 return best;
}
const coverCounts={};
for(let word=0;word<4096;word++){const k=wordcover(3,word);coverCounts[k]=(coverCounts[k]??0)+1;}
ok(coverCounts[4]===2048&&coverCounts[5]===2048);

```
