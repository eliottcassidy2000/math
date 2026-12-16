# The 64 Sudoku shadows give a weighted 8×8 tournament-tiling matrix

The [fixed-spine staircase](https://github.com/eliottcassidy2000/math/blob/ed52d09dda0173cf8eaaaac55fa9af4b2746c6dd/03-artifacts/explainers/08-tiling-picture.md) has six free chord bits at size five. The [column shadow](https://github.com/eliottcassidy2000/math/blob/32c2eb476541351f55404b50e60e895b71703734/research/sudoku-mod9-polynomial-shadow-and-exact-separator.md) has three four-state residue classes, one clean state and three repeated symbols per class. This is a dictionary for those marked carriers and their gluing, not for the twelve unrooted tournament classes or for the Sudoku solver's runtime. The [matrix-halves card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) supplies the marked strict triangular chart.

## 1. Pair the six chords by opposite edges

Send the nonspine pair (i,j), 0≤i<j≤4 and j−i≥2, to the edge (i,j−1) of a labeled K₄. Its six edges fall into the three opposite pairs. This is the unique partition of those six edges into pairs invariant under every K₄ relabeling: the unordered pairs of edges have two orbits, of sizes 3 (opposite) and 12 (adjacent). Match these three blocks to Sudoku's three named residue classes. Inside each block, assign 00 to clean and the three nonzero bit pairs to the three named repeated digits (six ways, fixed once chosen). Splitting the first and second bits into two three-bit words gives a genuine 8×8 address grid.

This identifies toggling a chord with toggling a bit in the corresponding encoding; it does not turn that toggle into a one-cell Sudoku edit. In one block the lightest clean-to-repeat change needs two symbols replaced, and repeat-to-different-repeat needs three, so the physical edit metric is not the Boolean cube's edge metric. The K₄ acts on its opposite pairs as a subgroup of the full block symmetry; it is not a claim about automorphisms preserving the declared directed five-vertex spine.

## 2. The stack gives the operation and the exact integer weights

The [box-conservation argument](https://github.com/eliottcassidy2000/math/blob/20de8307debe7d3a39806905380d627ce820fb59/research/sudoku-mod27-five-additive-trits.md) says each stack's three columns in a given residue class are either all clean or a permutation of the three repeated values. With class labels in F₂², the third column must equal the first XOR the second, but that is insufficient: in each block the first two are either both zero or distinct and both nonzero. For instance (0,a,a) obeys XOR and fails box conservation. So three independent blocks give **7³=343** ordered stack shadows, rather than 64². Every such word occurs, not just a necessary condition:

Use rows r=3i+j and columns c=3k+l with i,j,k,l∈{0,1,2}, starting from B[r,c]=(j+k mod 3)+3(i+l mod 3). In each chosen stack k and residue a, all the relevant cells have j=a−k mod 3. Either leave the high digits i+l unchanged, or replace them by π(l) for any permutation π of {0,1,2}. Each affected three-cell row portion in its box has only been permuted; hence every row and every box stays legal. Different (k,a) operate on disjoint cells. This realizes all seven choices in each of nine blocks, so exactly **7⁹=40,353,607** full ordered column-multiset profiles occur. This counts profiles, not physical board multiplicities. It refines the earlier 2⁹ binary support realization.

For a fixed first column with three-bit addresses x,y, its support is x OR y. A clean block gives one completion, and a repeated block gives two. Thus its exact 8×8 completion bank is
```
W(x,y)=2^popcount(x OR y),
W=[[1,2],[2,2]] ⊗ [[1,2],[2,2]] ⊗ [[1,2],[2,2]] .
```
The entry sum is 343. Its integer Smith factors are 1,2,2,2,4,4,4,8: the single factor is equivalent under unimodular operations to diag(1,2), and tensoring these operations is unimodular. In particular the matrix is nonsingular with determinant 2¹² but mod 2 it has rank one. The integer count is not captured by the parity array.

## 3. Which symmetries actually descend?

* Any affine bit map acting on all three columns and preserving the legal relation must fix zero, the unique first column with only one completion. It preserves block weight because the completion count is 2^weight. A two-dimensional coordinate block is carried to a coordinate block: if its two basis vectors landed in different blocks their sum would have weight two, not one. Conversely permuting blocks and applying any GL₂(F₂) in each block preserves the relation. The exact bit-linear group has order (6³)·6=1296, not the unrestricted six-bit affine group.
* If rows and columns of the particular 8×8 matrix are separately permuted, its only symmetries are simultaneous permutations of the three named coordinates. The row sum 3^(3−|x|)4^|x| identifies each weight level, and similarly on the columns. In the singleton-by-singleton submatrix the entry is 2 on the matching and 4 off it, forcing the two permutations to agree there. A word is then recovered by which singleton tests do not increase its union size. This gives exactly six symmetries of the fixed address split (plus transposition if exchanging shores is allowed). So the choice of a particular 8×8 rectangle is a real loss of symmetry, not just a new size.
* The twelve unrooted tournaments are a different quotient. The [archive's quotient replay](https://github.com/eliottcassidy2000/math/blob/ed52d09dda0173cf8eaaaac55fa9af4b2746c6dd/05-knowledge/results/mapgraph_descend_klein_S334.out) compares genuinely distinct merging rules on the same 64 tilings.

The second claim is about row/column permutations, not all bit permutations of the unsplit cube. Nothing in this calculation implies faster Sudoku solution or recovery.

## Exact replay

```javascript
const opts = [[-1,-1,-1],[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const mod=(x,p)=>((x%p)+p)%p;
const W=Array.from({length:8},()=>Array(8).fill(0)),seen=new Set();
const ok=A=>new Set(A).size===9;
for(const a of opts)for(const b of opts)for(const c of opts){
  const bank=[a,b,c];
  const grid=Array.from({length:9},(_,r)=>Array.from({length:9},(_,col)=>{
    const i=r/3|0,j=r%3,k=col/3|0,l=col%3,t=(j+k)%3;
    const q=k===0?bank[t][l]:-1;
    return t+3*(q<0?(i+l)%3:q);
  }));
  for(let k=0;k<9;k++){
    if(!ok(grid[k]))throw Error('row');
    const i=k/3|0,j=k%3;
    if(!ok(Array.from({length:9},(_,u)=>grid[3*i+(u/3|0)][3*j+u%3])))throw Error('box');
  }
  const columns=[];
  for(let l=0;l<3;l++)columns.push(bank.map((_,t)=>{
    const q=grid.map(row=>row[l]).filter(z=>z%3===t).map(z=>z/3|0);
    if(q.length!==3||mod(q[0]+q[1]+q[2],3)!==0)throw Error('moments');
    return new Set(q).size===3?0:q[0]+1;
  }));
  if(columns[0].some((q,t)=>(q^columns[1][t])!==columns[2][t]))throw Error('XOR');
  seen.add(JSON.stringify(columns));
  W[columns[0].reduce((s,q,i)=>s+((q&1)<<i),0)]
   [columns[0].reduce((s,q,i)=>s+((q>>1)<<i),0)]++;
}
if(seen.size!==343)throw Error('stack count');
for(let i=0;i<8;i++)for(let j=0;j<8;j++){
 const d=(i|j).toString(2).replace(/0/g,'').length;
 if(W[i][j]!==2**d)throw Error('matrix');
}
console.log(W,seen.size,7**9);
```
