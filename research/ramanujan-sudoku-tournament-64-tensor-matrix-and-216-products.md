# Three Sudoku ghost registers in an 8 by 8 tournament-tiling chart

## The marked identification

Start from the [Sudoku column shadow](https://github.com/eliottcassidy2000/math/blob/32c2eb476541351f55404b50e60e895b71703734/research/sudoku-mod9-polynomial-shadow-and-exact-separator.md), with symbols r+3t. For each fixed residue r modulo 3 a column passing every additive polynomial test modulo 9 has one of four states: the distinct triple, or three copies of t for one of three t's. These are unordered column multisets; there are 64, including exactly one clean column.

In the [marked tournament chart](https://github.com/eliottcassidy2000/math/blob/18101f9e351c88b828b623bbb306a58b006bf8cc/05-knowledge/results/fermat_64_seam_tilings_27_frobenius_catalan_20261212.md), freeze 1→2→3→4→5. The free chord bits pair as (13,14), (15,24), (35,25). Each pair stores one four-state register: 00 means distinct, and the other three bit pairs stand for the repeated t's, in a once-chosen order. This identifies the clean column with the forward tiling. The three mod-27 repair bits are exactly the indicators of a nonempty chord pair. This is an identification of marked states, not of edit graphs. If changing a fiber's repeated symbol is one Sudoku register move, each four-state local graph is K4, while a single-chord edit gives Q2. Even their degrees, 9 and 6 on the full banks, differ.

Path reversal combined with global converse exchanges the first and third pairs without changing their internal coordinates. The Sudoku-side permutations of the three repeated symbols within a residue class are algebraic relabelings of the ghost bank, not physical path relabelings. In fact the automorphism group of the directed marked spine itself is trivial. The ordinary unmarked five-vertex metagraph has 12 types ([A000568](https://oeis.org/A000568)); neither carrier has 64 unmarked types.

## An equivariant 8 by 8 matrix and its exact multiplication closure

The [matrix-halves atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) separates marked addresses from matrix products; the [8 by 8 Hamming tensor](https://github.com/eliottcassidy2000/math/blob/ea7d5c807a21d145eab782229a0102079d2c2a16/05-knowledge/results/slack_seminar_hamming_tensor_exact_trusted_distance_profile_20261210.md) uses two labeled three-bit axes for a different class of matrices. Use those same axis sizes here, but take three two-dimensional tensor factors over F2. On one factor identify the named ghost tags with the three nonzero vectors u. Put M(0)=I and M(u)v=v+<u,v>u, for the standard alternating pairing. The three matrices M(u) are exactly the involutions of GL(2,2); conjugating by a change of basis sends M(u) to M(gu), so *every* permutation of the three ghost tags survives, fixing clean. Define

    B(u0,u1,u2) = M(u0) ⊗ M(u1) ⊗ M(u2).

The factors and basis coordinates are marked. Equality of nonzero pure tensors forces equality of each factor up to scalars, and F2 has no nontrivial scalar, so these are 64 distinct binary 8 by 8 matrices. Matrix multiplication below is ordinary row-by-column multiplication **over F2**, not the integer multiplication of page contents. Relabeling ghost tags conjugates tensor factors; exchanging residue classes exchanges whole factors. Thus the marked spine's reversal/converse agrees with a tensor-leg reflection.

There is an exact closure obstruction: different nonidentity choices on the same factor multiply to an order-three permutation of the nonzero vectors, not to a ghost or clean label. Equal ghost tags cancel and a clean tag is neutral. The whole two-product set is already S3³, of order 216: in each coordinate every permutation is a product of two members of {I, three transpositions}. Pure-tensor uniqueness makes the 216 products distinct. Thus an 8 by 8 product can carry a composition, but no four-state product of these tag-equivariant matrices can carry it without two extra local states. The same comparison marks a sharp distinction between XOR of paired chord bits and composing tag operations. In one factor XOR sends two distinct ghosts to the remaining ghost, while matrix composition sends them to an order-three permutation, with its direction depending on order.

A physical Sudoku check: within one stack and one residue class the row/box constraints sum to three copies of each symbol across the stack. The only possible triples of local column registers are therefore all clean, or the three different ghost tags. In either case the product of the three local matrices equals the middle one: for distinct transpositions a,b,c, conjugation gives c=bab, and abc=b. Hence product of the three *full* B matrices equals the middle matrix for any such stack, independently of which column is chosen as middle. This necessary relation alone is not a legality check: the same law holds for three equal transpositions. It describes an actual consequence of marked box conservation, not a general matrix identity on the 64-bank.

## Sharp separation by rank

For a pair of distinct columns let a be the number of coordinates comparing clean to ghost, and b the number comparing two different ghost tags. The rank of their matrix difference is

| Case | Rank |
|---|---:|
| b=0 | 4 |
| b=1 | 8 |
| b=2, a=0 | 4 |
| b=2, a=1 | 6 |
| b=3 | 6 |

Proof: left multiply by the inverse of the first matrix. In the resulting relative tensor, a factors have order two and b have order three, with the rest identity. Over F4, an order-three factor has eigenvalues w and w². Only the eigenvalue-one space of the order-three part contributes to the kernel after subtracting I: on other eigenspaces the remaining unipotent part cannot introduce eigenvalue one. Its dimension, including the factors not of order three, is 2^(3−b)(2^b+2(−1)^b)/3, by the three-class count of signs modulo 3. If a>0, the involution part has exactly half that fixed dimension: one nontrivial two-dimensional involution is the regular F2[C2]-module, and its tensor with any C2-module with diagonal action is free. Explicitly in the two swapped copies, fixed vectors are (v,gv). Subtracting the resulting kernel dimension from eight proves the table. In particular, a single tag change from one ghost to another has full rank, unlike a change between clean and ghost.

The 2016 unordered pairs have rank counts 684,432,900 for ranks 4,6,8. Count independently by taking four ordered equal choices, six ordered clean/ghost choices, and six ordered distinct-ghost choices at each of the three positions, then halve. Minimum rank distance four corrects one arbitrary rank-one additive error, sharply: split a rank-four difference into two rank-two matrices and the same received word is then possible from both. This is rank noise on the disclosed binary matrix, not the same error model as a wrong mod-27 Sudoku report, nor the entry-distance code already studied for doubly marked binary matrices.

## Standalone exact replay

```js
const S=[[2,1],[3,1],[2,3],[1,2]];
const A=Array.from({length:64},(_,m)=>Array.from({length:8},(_,i)=>
  Array.from({length:8},(_,j)=>[0,1,2].every(k=>
    S[m>>2*k&3][i>>k&1]>>(1-(j>>k&1))&1)?1<<j:0).reduce((a,b)=>a|b,0)));
function rank(v){
  const a=v.slice();let k=0;
  for(let j=0;j<8;j++){
    let t=a.findIndex((x,i)=>i>=k&&(x>>j&1));if(t<0)continue;
    [a[k],a[t]]=[a[t],a[k]];
    for(let i=k+1;i<8;i++)if(a[i]>>j&1)a[i]^=a[k];
    k++;
  }
  return k;
}
const G=new Set(), H={};
for(let i=0;i<64;i++)for(let j=0;j<64;j++){
  G.add(A[i].map(row=>A[j].reduce((a,b,k)=>a^((row>>k&1)?b:0),0)).join(','));
  if(i<j){const d=rank(A[i].map((v,k)=>v^A[j][k]));H[d]=(H[d]||0)+1;}
}
if(G.size!==216 || H[4]!==684 || H[6]!==432 || H[8]!==900)throw Error('replay');
```
