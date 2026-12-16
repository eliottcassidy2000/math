# The two 64s share a six-switch address, not all their operations

The [mod-9 column ambiguity](https://github.com/eliottcassidy2000/math/blob/32c2eb476541351f55404b50e60e895b71703734/research/sudoku-mod9-polynomial-shadow-and-exact-separator.md) is a fiber of unordered column multisets: each residue class has either its three symbols once, or three copies of one of them. This is not a quotient used by the [Sudoku solver](https://github.com/archie-mckenzie/subexponential-sudoku/blob/main/docs/offset-algorithm.md). The [marked size-five tournament tiling](https://github.com/eliottcassidy2000/math/blob/4ccf6bedd07d8657238a94e1825db3be44105cca/05-knowledge/results/cauchy_tournament_tiling_triangular_tensor_integral_border_rank_20261212.md) has a fixed ascending Hamilton spine and six free arcs, identified by the strict upper entries of a four-index square. It is not 64 tournament isomorphism classes.

## Exact six-bit comparison

Each Sudoku residue class has a canonical Klein four group: take the clean outcome as zero, give every repeated-symbol outcome order two, and add two distinct nonzero outcomes to obtain the third. Every relabeling of the three symbols respects this operation. The full fiber is a product of three such groups.

Index the six marked tournament switches by (12,13,14,23,24,34) in the four-index strict square, and group them into opposite pairs (12,34), (13,24), (14,23). After naming the residue classes and matching their three repeated symbols to 01,10,11, the two 64-state spaces are **isomorphic for XOR**. Write x for the first bits of the three pairs and y for their second bits. A state is now just the named cell (x,y) of an 8×8 square; its defect set is x OR y. This separates two uses of the 8×8 square: 64 **addresses** only take six bits to name one, whereas an arbitrary binary marking of all 64 addresses takes 64 bits. The latter has 28 strict slots on each side plus 8 diagonal slots, by the marked two-triangle codec. Nothing here improves the actual solver runtime.

## The largest sector where XOR is also matrix composition has 16 states

Write X for the strict 4×4 matrix at a tiling. The archived multiplication uses the marked middle index, and the unitriangular law on I+X is X+Y+XY over F₂. The six-bit identification transports this law to a noncommutative law on the Sudoku addresses, **not** to their canonical XOR. For example E₁₂E₂₃=E₁₃ but E₂₃E₁₂=0.

In fact the largest subfamily on which *every pair of inputs* composes exactly by XOR has size **16**, and is unique in these fixed coordinates. If XY=0 for every X,Y in a family, the same is true of its linear span L. Let U be the sum of the images of maps in L. Then U lies in the kernel of every map of L. If dim U=r, all maps in L belong to Hom(F₂⁴/U,U), of dimension r(4−r)≤4. Equality forces r=2 and all such maps. For this full space to be strict upper triangular, every index in the possible support of U must precede every index in the possible support of a covector vanishing on U. Indeed U contains some vector with a nonzero entry at each such index; choose it and a covector and test their rank-one map. If t is the largest used index in U, every covector vanishing on U vanishes at indices ≤t, hence U is exactly the initial coordinate space with t indices. Equality therefore forces U=span(e₁,e₂) and the strict sector (13,14,23,24). That is two entire opposite pairs and the third pair fixed at 00. The 16 states attain the bound: their products XY vanish. This is why one residue class has to stay clean in the largest exact composition sector.

## Physical column edits need more than six switches

Measure distance by the fewest symbol substitutions between unordered columns (equivalently half the L¹ distance between multiplicity vectors). In one residue class the clean state is distance 2 from each bad outcome, and distinct bad outcomes are distance 3. Across classes the distances add. The exact minimum is **12 weighted Hamming bits** for all 64 states. For ordinary integer Hamming distance the metric itself is impossible (three bad outcomes have pairwise odd distances); the exact minimum for **twice** the edit distance is **27 unweighted bits**.

For one class any weighted Hamming representation gives four singleton cuts of weights s₀,s₁,s₂,s₃ and three two-versus-two cuts of weights t_i, where the latter cuts pair 0 with i. Ignore constant coordinates and combine repetitions. The bad–bad distances force s_i+t_i=3/2 for each i>0. The good–bad distances then force t₁=t₂=t₃=t and s₀+t=1/2. Thus the three bad singleton cuts are all necessary, and either the clean singleton or all three balanced cuts must also be used. The unique minimal support is four cuts, attained at t=0 with weights 3/2 on each bad singleton and 1/2 on the clean singleton. For twice the distance the same equations give s_i+t_i=3 and s₀+t=1. Integer weights force t=0 or 1; the total is respectively 10 or 9. Choose the latter: duplicate each bad singleton and use each balanced cut once.

A binary cut on the product cannot save bits by mixing classes. For any two states, recombining coordinates between them is an edit-distance geodesic. If the two states agree on a positively weighted cut bit then every such recombination must agree on that bit, by equality in the triangle inequality, separately in every cut. Therefore both cells of the corresponding binary partition are products of subsets of the three factors. A nontrivial product whose complement is also a product can restrict only one factor: with two proper restrictions, recombine points that violate different restrictions to enter the original product from its complement. Thus the one-class minima add. This quantifies exactly what the six-switch address forgets.

## An 8×8 matrix read and its integral ranks

For r=0,1,2,3 let M_r(x,y)=1 if the number of defective classes in (x,y) is r, and 0 otherwise. The matrices are the coefficient matrices of the single tensor
```
[[1,z],[z,z]] ⊗ [[1,z],[z,z]] ⊗ [[1,z],[z,z]].
```
On the main diagonal y=x the defect profiles occur 1,3,3,1 times; on the reflected diagonal y=x XOR 111 all eight cells are in the all-defective stratum. More generally, the translated diagonal y=x XOR v forces the classes in v to be defective, leaving the others free. This uses the relative diagonal marking from the old matrix atlas, not any product of Sudoku boards.

For the rank comparison use the inclusion matrix Z indexed by subsets of {1,2,3}, with Z[x,S]=1 if x⊆S. It is unimodular in size order. Inclusion–exclusion gives M_r=Z D_r Z^T with D_r[S,S]=(-1)^(r−|S|) binom(3−|S|,r−|S|), and entries zero if the binomial is out of range. In particular the four F₂ ranks are (1,4,4,8), whereas the integral Smith entries are
```
r=0: 1,0,0,0,0,0,0,0
r=1: 1,1,1,3,0,0,0,0
r=2: 1,1,1,1,2,2,6,0
r=3: 1,1,1,1,1,1,1,1
```
Equal binary rank in the two middle layers thus forgets different integral multiplicities.

## Transfer ledger

- [March universal square codec](https://github.com/eliottcassidy2000/math/blob/13d150f71366ba520f219679b2c5f34334455e2c/04-computation/universal_binary_codec_s328.py): useful two-halves idea. For a full square use two **equal-sized** strict halves as in the later marked chart; keeping a smaller second half would omit bits.
- [Perpendicular-diagonal matrix trace atlas](https://github.com/eliottcassidy2000/math/commit/4ee030eb6cb0c4242770bc7bd41e41b7153c11f1): the relative diagonal matters. Here its simplest observable is which Sudoku classes are forced to be defective, not a matrix trace identity about the solver.
- [Rule 30 first-column ambiguity archive](https://github.com/eliottcassidy2000/math/commit/62a54748d38e5412eb7941b2b328caf9fc71000f) uses a first-column ambiguity of a different kind. The deliberate transfer is to preserve a named state through every continuation; neither its rare-event Poisson law nor the solver’s subexponential runtime transfers to these 64 local multisets.

## Replay
```js
const assert=require('node:assert/strict');
const pop=x=>x===0?0:(x&1)+pop(x>>>1);
const code4=a=>[1,2,3].map(k=>+(a===k)).concat(+(a!==0));
const code9=a=>[1,2,3].flatMap(k=>[+(a===k),+(a===k)])
 .concat([1,2,3].map(k=>+(a!==0&&a!==k)));
const diff=(u,v)=>u.map((x,i)=>+(x!==v[i]));
const states=[...Array(64)].map((_,i)=>[i&3,(i>>>2)&3,i>>>4]);
const enc=(u,f)=>u.flatMap(f);
const s=x=>x.reduce((a,b)=>a+b,0);
for(const x of states)for(const y of states){
 const d=s(x.map((t,i)=>t===y[i]?0:t&&y[i]?3:2));
 assert.equal(s(diff(enc(x,code9),enc(y,code9))),2*d);
 assert.equal(s(diff(enc(x,code4),enc(y,code4)).map((v,i)=>v*(i%4===3?1:3))),2*d);
}
function C(n,k){if(k<0||k>n)return 0;if(k===0||k===n)return 1;return C(n-1,k-1)+C(n-1,k);}
const Z=[...Array(8)].map((_,x)=>[...Array(8)].map((_,S)=>+((x&S)===x)));
const ranks=[];
for(let r=0;r<=3;r++){
 const d=[...Array(8)].map((_,S)=>((-1)**(r-pop(S)))*C(3-pop(S),r-pop(S)));
 for(let x=0;x<8;x++)for(let y=0;y<8;y++)
  assert.equal(s(d.map((a,i)=>a*Z[x][i]*Z[y][i])),+(pop(x|y)===r));
 ranks.push(d.filter(a=>a%2!==0).length);
}
assert.deepEqual(ranks,[1,4,4,8]);
console.log({pairs:64**2,ranks});
```
