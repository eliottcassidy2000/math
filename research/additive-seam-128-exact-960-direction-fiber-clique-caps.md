# Exact unrestricted minimum at 128 additive-seam rows: 960

**Theorem.** For any assignment f:F₂⁷→(F₂⁷)*, at least **960** unordered row pairs xy fail the comparison, where failure means (f(x)+f(y))(x+y)=0. Equality is attained and forces eight parallel affine four-flats as the bad-pair cliques. On named rows there are **11,811** optimal bad masks and **3,170,491,170,816** optimal covector assignments. This closes the previous 944–960 bracket, without assuming that f is quadratic or of any bounded degree.

We use two verified inputs from the 64-row work: [224 and its eight-fiber equality classification](additive-seam-64-all-minimizers-three-bit-pullbacks.md), and [every nonoptimal 64-row count is at least 232](https://github.com/eliottcassidy2000/abstract-structures/blob/71748fd472a858d9165e51e3506cf46055ee7b42/matrix-tournament/additive-seam-post-optimum-gap-and-128-floor.md). A [rigid-half cross bound](https://github.com/eliottcassidy2000/math/blob/94ea61d69056a21195ae0c7bdd45b4941b417a42/research/additive_seam_rigid_hyperplane_cross_cost.md) then gives 224+512+224=960 when one 64-half is optimal, and [Heraclitus's conditional join rigidity](https://github.com/eliottcassidy2000/math/blob/df579691a2e7b306dc18b9409ca55a99429de0e0/research/heraclitus_additive_seam_64_optimal_masks_rigidity_20261213.md) forces the global quotient at equality. The missing step is to prove that every board with ≤960 has such a half.

## Pair one direction and retain the full four comparisons

Suppose E≤960 but every 64-half is nonoptimal, so has at least 232 errors. Summing the 254 half-counts gives 63E≥254·232, because each bad pair belongs to 63 affine halves. Hence E≥936. In any direction d≠0, let m count the failed pairs of that direction among the 64 parallel two-row fibers. For each of the 64 normals n with n(d)=1, take the two parallel halves: every failed direction-d pair is cut, while every other failed pair is internal for exactly 32 of these normals. This gives 32(E−m)≥64·464, or m≤E−928≤32. Since the m's over the 127 nonzero directions sum to E≥936, some direction has 8≤m≤32.

As in the [64-row direction-pair proof](additive-seam-64-exact-224-direction-pair-quotient.md), lift rows to a_x=(x,f(x)) in the fourteen-dimensional nondegenerate quadratic space Q(x,l)=l(x), with polar form B. A good comparison is Q(a_x+a_y)=1. For a fiber P put v_P=a_x+a_(x+d). For any two fibers P,R the parity of the four joining errors is B(v_P,v_R)=Q(v_P)+Q(v_R), since their horizontal component is the shared d. Thus a good–bad fiber pair costs at least one error, and a nonclean good–good pair costs at least two. Let G be the graph on g=64−m good fibers whose edges mean all four joining comparisons are good. If M_G is the number of its missing edges then
`E ≥ m(65−m)+2M_G.`

## Two sharp common-neighbor caps

A clique of five fibers in G has at most four common neighbors. Indeed label representatives a_i and their partner differences v_i (i=0,…,4), and let u_i=a_i+a_0 for i≥1. The good comparisons give B(u_i,v_0)=1 and B(u_i,v_j)=δ_ij for j≥1. Hence the four vertical vectors w_j=v_j+v_0 are independent, because their pairing matrix with the u_i is I+J in dimension four over F₂ and is nonsingular. Each vertical covector vanishes on d because all Q(v_i)=1. If a lift y belongs to a common neighboring fiber, put w=y+a_0. Comparing to both endpoints of each chosen fiber gives B(w,v_0)=1 and B(w,v_j)=0 for j≥1. Accordingly the address of w satisfies four independent affine equations from B(w,w_j)=1. There are only eight possible addresses, in pairs under d, so at most four common neighboring fibers.

A clique of six fibers has at most two common neighbors. Anchor the resulting good twelve-point clique. Its eleven anchored vectors x_i have Q=1 and pairwise polar product 1. Their Gram matrix has rank ten and its only possible dependency is the all-ones relation. If r=∑x_i=0 then there is no common neighboring row: such a lift w relative to the anchor must satisfy B(w,x_i)=1 for all eleven, whose sum would be 1=0. If r≠0 then the eleven vectors are independent and those eleven constraints define a three-dimensional affine subspace of the fourteen-dimensional polar space. The direction space contains r, and Q(r)=11+binom(11,2)=0 while B(w,r)=1. Thus translation by r swaps Q(w)=0 and Q(w)=1 in this affine subspace. Exactly four candidate lifts satisfy also Q(w)=1, as required for the comparison to the anchor. Each common neighboring fiber consumes two such lifts, proving the cap.

Finally G has clique number at most eight: a good seventeen-row clique would have sixteen anchored vectors with off-diagonal polar Gram matrix all ones, nonsingular in even dimension, impossible in dimension fourteen.

## Count the missing fiber edges, including equality

Let D_r(s) be the number of missing pairs in the balanced r-partite Turán graph on s vertices. Split by the largest clique in G.

1. **At most five:** M_G≥D₅(g).
2. **Exactly six:** Fix a six-clique. Each of its six five-subsets already has one common neighbor within the clique, so at most three outside. Thus at most 18 outside vertices can have five neighbors on the clique; none have six. Crossing missing pairs number at least 2(g−6)−18. The outside contributes at least D₆(g−6).
3. **Exactly seven:** Fix a seven-clique. Each of its 21 five-subsets has two common neighbors inside it and hence at most two outside. If a outsiders have six neighbors on the clique and b have five, 6a+b≤42. Crossing missing pairs are at least 3(g−7)−2a−b≥3(g−7)−42. The outside contributes at least D₇(g−7).
4. **Exactly eight:** Fix an eight-clique. Every six-subset already has two common neighbors inside the clique. No outside vertex can have as many as six neighbors in the clique. Thus the cut loses at least 3(g−8) pairs and the exterior at least D₈(g−8).

Substitute each expression in E≥m(65−m)+2M_G and take their minimum. For m=8 the four missing-pair bounds are 286,266,252,264, so E≥456+2·252=960. For all m=9,…,32 the bound is strictly larger than 960 (the replay verifies the 24 remaining integers; the next smallest is 990).

At equality m=8, the exactly-seven branch must attain equality in all its inequalities, including D₇(49)=147 missing pairs on the outside. By Turán equality its exterior is a complete balanced seven-partite graph with seven fibers per class. Pick one fiber from each of six classes: all seven fibers in the seventh class are their common neighbors. This contradicts the two-neighbor cap for a six-clique. So even E=960 cannot occur with all halves nonoptimal.

## Attainment, masks, and higher-rank floor

The three-bit projection to F₈ with inversion and binary trace from the [64-row exact proof](additive-seam-64-exact-224-direction-pair-quotient.md) gives all edges good between different fibers. There are eight 16-point fibers, so E=8·binom(16,2)=960. Every minimizing board has an optimal 64-half by the preceding argument. Conditional join rigidity therefore gives the eight parallel affine four-flats globally. Equivalently the error mask is equality on a rank-three linear quotient. There are [7 choose 3]_2=127·126·124/(7·6·4)=11,811 possible kernels. For each mask, the difference of any two assignments is exactly a common covector plus an alternating bilinear form, by the [invisible-correction lemma](additive-seam-64-all-minimizers-three-bit-pullbacks.md); that gives 7+binom(7,2)=28 free bits and the stated raw assignment count.

By averaging all 128-point affine flats, every larger rank has error density at least 960/binom(128,2)=15/127. This is not a proof of an exact optimum at 256 rows.

Three distinct mechanisms cooperate: the 64-row paired-direction identity supplies the four-entry parity, the 64-row binary divisible-code gap supplies a genuinely stronger half input, and the finite-field inverse/trace quotient supplies equality. The short greedy frontier in [A203069](additive-seam-64-exact-224-direction-pair-quotient.md#a203069-bounded-displacement-need-not-give-eventual-periodicity) is an analogy, not a hypothesis of this proof: the state that rules out suboptimal boards here is the common-neighbor cap, not just a count of errors.

### Exact numerical replay

This checks the directional deficit table, the 128-row inverse/trace witness on all 8,128 row pairs, and the assignment-count arithmetic. The geometric caps and Turán steps above are analytic.

```js
const assert=b=>{if(!b)throw Error('failed')};
const C=n=>n*(n-1)/2,D=(n,r)=>{const q=Math.floor(n/r),v=n%r;return (r-v)*C(q)+v*C(q+1);};
let table=[];
for(let m=8;m<=32;m++){
 const g=64-m;
 const d=[D(g,5),2*(g-6)-18+D(g-6,6),3*(g-7)-42+D(g-7,7),3*(g-8)+D(g-8,8)];
 table.push([m,...d,m*(65-m)+2*Math.min(...d)]);
}
assert(table[0].join(',')==='8,286,266,252,264,960');
assert(table.slice(1).every(x=>x.at(-1)>960));
assert(D(49,7)===147&&63*935<254*232&&32*(960-928)===1024);
function mult(x,y){let z=0;while(y){if(y&1)z^=x;y>>=1;x<<=1;if(x&8)x^=11;}return z;}
function tr(x){const w=mult(x,x);return x^w^mult(w,w);}
const inv=Array.from({length:8},(_,x)=>x?Array.from({length:8},(_,y)=>y).find(y=>mult(x,y)===1):0);
let ct=0;
for(let x=0;x<128;x++)for(let y=x+1;y<128;y++){
 const a=x&7,b=y&7,good=tr(mult(inv[a]^inv[b],a^b));
 assert(good===Number(a!==b));ct+=1-good;
}
const masks=127*126*124/(7*6*4);assert(ct===960&&masks===11811&&BigInt(masks)*(1n<<28n)===3170491170816n);
console.log({rows:table.length,upper:ct,masks,assignments:"3170491170816"});
```
