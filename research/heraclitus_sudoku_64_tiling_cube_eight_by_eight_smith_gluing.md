# The two marked banks of 64 have an exact 8×8 comparison, but not one gluing law

The [64 Sudoku column multisets](https://github.com/eliottcassidy2000/math/blob/32c2eb476541351f55404b50e60e895b71703734/research/sudoku-mod9-polynomial-shadow-and-exact-separator.md) have, for each residue class modulo three, one distinct-triple state and three constant-triple states. The [64 size-five marked tilings](https://github.com/eliottcassidy2000/math/blob/a0fdcc7e35281d107cb71660125ffdc318abcc0e/05-knowledge/results/riemann_64_seam_tilings_tetrahedral_cubic_catalan_dictionary_20261212.md) fix the four arcs of a directed spine and freely flip the other six. Keep these marked sets, not the tournament isomorphism classes.

## Name the 8×8 board

Shorten each free chord (i,j) to (i,j−1), the archived tetrahedron model. Its three opposite-edge pairs 01|23, 02|13, 03|12 correspond to the marked five-spine chord pairs **02|24, 03|14, 04|13**. Register one pair to each digit residue. Code a distinct triple as 00 and the three repeated digits as 01, 10, 11 in a fixed order. In the tiling, 0 means forward along the spine convention. The three first bits are a row address in {0,1}^3 and the three second bits a column address in {0,1}^3. This puts the 64 states on the **cells** of one 8×8 square. At the level of sets this is exact; bitwise XOR does not by itself tell whether two Sudoku columns can share a stack.

## A second, operational 8×8 binary matrix

Fix one residue and look at its codes in the three columns of a Sudoku stack. The boxes force total high-digit multiplicity (3,3,3). A repeated triple contributes a permutation of (2,−1,−1) to the defect. The only allowed stack states are
\[
 (00,00,00)\quad\text{or any permutation of}\quad(01,10,11).
\]
This refines the [prior nine binary stack marks](https://github.com/eliottcassidy2000/math/blob/20de8307debe7d3a39806905380d627ce820fb59/research/sudoku-mod27-five-additive-trits.md) by retaining the three named colors.

Put the length-three first-bit word of the columns on the rows and the corresponding second-bit word on the columns of a new 8×8 binary matrix K. There is a 1 at (000,000), and otherwise precisely when the two words are **different weight-two words**. In the active order (000,011,101,110), K is [1]⊕(J₃−I₃), padded with four zero rows and columns. Equal nonzero weight-two words would give one clean and two identical defective codes: XOR vanishes but box conservation fails.

For all three residues this reshape is K⊗K⊗K, compressed to 64 active rows and 64 active columns. It has **343** ones. Over Q it has rank **64**; over F₂ its rank is only **27**. The active local Smith factors are (1,1,1,2) (a unit two-minor and determinant 2 for J₃−I₃). Tensoring the integral basis changes gives invariant factors **1,2,4,8** with multiplicities **27,27,9,1**. The inverse of the active operator needs a factor eight, and eight is sharp. Thus the 8 here is also a genuine three-bit precision cost, separate from the board address.

Column-oriented view: two labels x,y in (F₂²)^3 can merge iff they have the same defect support and differ in every active group; then the third is x XOR y. A label with r defects has exactly 2^r possible partners. Among the 64 marked tilings the partner counts 1,2,4,8 occur respectively on 1,9,27,27 labels. The partial operation does not become ordinary matrix multiplication: on one group set e_a e_b=e_(a+b) for distinct nonzero codes, e_0²=e_0 and disallow all other pairs by making their product zero. For distinct nonzero a,b, (e_a e_a)e_b=0 but e_a(e_a e_b)=e_b. The original three-column tensor, rather than an associative binary multiplication, is what transports.

## The masks are physically realizable, and the common flip symmetry is smaller

Index row by (band b, within-band r), column by (stack c, within-stack j), all modulo three. Start with low digit r+c and high digit b+j. For one stack c and low digit a, in each band there is just one row r=a−c to edit. Permute its three high symbols within the same box. The resulting three permutations of high symbols can form a Latin square (12 choices), giving the clean mask, or be identical (6 choices), giving each defective color permutation. These are all possibilities in this template: if any column is defective, the conservation law forces all three defective with three different colors. All nine (c,a) blocks have disjoint support. Thus all 7^9 abstract stacked multiset patterns occur; this particular construction gives 18^9 valid-row-and-box boards passing the moments, and 12^9 real Sudoku boards, not a count of all such boards.

An isometry of the marked flip cube respecting this genuine stack relation fixes the clean label, the only label that can be tripled with itself. It therefore permutes bits without translating them. Among its six one-bit neighbors, two different neighbors can be partners exactly when they belong to the same two-bit block. Thus the common cube symmetries are exactly the pair permutations and within-pair swaps, of order 2³·3!=48. These are coordinate symmetries, not 48 automorphisms of a five-vertex tournament. The actual tournament quotient in the linked archive forgets the spine and has different fibers.

The [pinned solver guide](https://github.com/archie-mckenzie/subexponential-sudoku/blob/36addf7584e654d578f808130934340404299cbe/docs/offset-algorithm.md) keeps full column–digit requests after the row/box checks. This comparison describes the mod-9 **shadow** only; it is not a replacement for the integer squared offset marker or a new asymptotic solver.

## Replay

```js
const K=Array.from({length:8},(_,u)=>Array.from({length:8},(_,v)=>
 +(u===0&&v===0 || [3,5,6].includes(u)&&[3,5,6].includes(v)&&u!==v)));
const ok=(x,y)=>[0,2,4].every(i=>{const a=(x>>i)&3,b=(y>>i)&3;return a===0&&b===0||a!==0&&b!==0&&a!==b;});
let cnt=0;const hist={};
for(let x=0;x<64;x++){
 let g=0;for(let y=0;y<64;y++)if(ok(x,y)){cnt++;g++;}
 hist[g]=(hist[g]||0)+1;
}
if(cnt!==343||K.flat().reduce((a,b)=>a+b)!==7||String(Object.values(hist))!=="1,9,27,27")throw Error("stack");
const P=[];for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++)if(new Set([a,b,c]).size===3)P.push([a,b,c]);
let good=0,bad=0;const images=new Set();
for(const a of P)for(const b of P)for(const c of P){
 const cols=[0,1,2].map(i=>[a[i],b[i],c[i]]);
 if(!cols.every(t=>t.reduce((x,y)=>x+y)%3===0))continue;
 const r=cols.map(t=>new Set(t).size===1?t[0]+1:0);
 if(r[0])bad++;else good++;images.add(r.join(""));
}
if(good!==12||bad!==6||images.size!==7)throw Error("physical lift");
```
