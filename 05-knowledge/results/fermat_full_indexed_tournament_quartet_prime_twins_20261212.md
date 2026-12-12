# Four-way tournament collisions invisible to every indexed path-block read

**Proved, with exact census through order seven.** There are four strong, mutually nonisomorphic and nonconverse seven-vertex tournaments with the same score multiset and the same entire indexed forward-adjacency distribution. Three of the four are prime for tournament substitution. Substituting these blocks produces **4^k** strong nonisomorphic tournaments on **7k+2** vertices, all with one score list and one full indexed distribution. This is a larger alphabet than [Lagrange's independently proved five-vertex cube](https://github.com/eliottcassidy2000/math/commit/63f5fecd30a181a40c35a443b2243ec44906d2ef), with the separate advantage that the quartet includes prime seeds; it does not claim a four-way cube of single arc edits. At order six we also find a minimal prime-to-prime twin pair.

## 1. Substitution for every indexed position, not only the histogram

For a tournament H on n vertices write G_H(z_1,...,z_(n−1)) for the sum over permutations of the squarefree monomial having variable z_j iff the adjacent arc at position j points forward. Its coefficients retain exact masks. The ordered path-block read selecting forced positions S is the sum of coefficients over masks containing S. Conversely these readings recover all coefficients by Boolean inversion. This is equivalent to the full [Rédei–Berge data](https://arxiv.org/abs/2307.05569); integer odd-cycle packing types are its power-sum coordinates. No particular color-label convention is needed since reversing all permutations or replacing every mask by its complement is an invertible change of read.

Take a quotient tournament and fix a global sequence of module labels with prescribed multiplicities. The choice of actual vertices is exactly one independent permutation within each module. The global variables at junctions between unequal labels give a deterministic cross-module monomial, using the quotient arcs. For the local variable at the jth adjacency of one module, set it equal to the corresponding global variable if those two occurrences are consecutive globally, or to 1 if a gap separates them. Thus the contribution of the fixed label word is the cross-module monomial times a product of the specialized G_H's. Sum over label words. This extends [Ramanujan's unindexed substitution law](https://github.com/eliottcassidy2000/math/commit/e81ab2f681aa4b080a673523c0469a77e64c546c) and agrees with Lagrange's independent full-profile substitution. An external context preserving modules cannot recover information lost by these full reads.

## 2. Census and prime twins

A board mask uses pairs i<j in lexicographic order, starting at bit zero; a set bit means i beats j. Equivalently a row integer has bit j set when that vertex beats j. Compare up to isomorphism **and global converse**; the distributions are converse-invariant by the symmetric-function identity (or reversal of indexed blocks). Exact enumeration gives:

| n | Classes up to isomorphism and converse | Distinct indexed distributions | Classes of prime tournaments up to the same equivalence |
| ---: | ---: | ---: | ---: |
| 3 | 2 | 2 | 1 |
| 4 | 3 | 3 | 0 |
| 5 | 10 | 8 | 3 |
| 6 | 34 | 29 | 9 |
| 7 | 272 | 203 | 126 |

The two five-vertex collision classes in this mask convention are {2,5} and {8,10}; neither contains two prime members. At order six the only twin pair among the prime classes is masks **154 and 177**, with common scores (1,2,2,3,3,4). The row encodings are (52,17,2,7,12,30) and (34,20,1,7,13,30). Their directed four-cycle counts are respectively 6 and 7, so even converse cannot identify them. Both are prime by the direct module test. Here prime means there is no homogeneous vertex subset of size between 2 and n−1, not an assertion about prime order.

The seven-vertex quartet is:
```
mask  rows                     prime  #C4  #C6  sorted triangle participations
 556  88,33,3,6,14,29,62        no       16   16   3,3,3,4,4,6,7
 697  114,40,3,5,14,28,62       yes      16   16   2,3,4,4,5,5,7
1192  80,73,3,5,14,31,60        yes      15   15   2,3,4,4,5,6,6
1193  82,72,3,5,14,31,60        yes      15   16   2,3,4,4,5,6,6
```
Their scores are (2,2,2,3,3,4,5). The common odd-cycle data are C3=10, C5=20, C7=6 and C33=4, with no other nontrivial packing types possible at order seven. This independently certifies equality of the entire polynomial by Grinberg–Stanley. The even-cycle and triangle-participation columns separate all four, also from one another's converses. The minimum ordinary arc-flip distances after relabeling are respectively
```
0 2 2 3
2 0 2 2
2 2 0 1
3 2 1 0
```
so within this quartet there is exactly one edge of the usual unmarked flip metagraph. The table compares the selected orientations up to relabeling, not up to reversal.

## 3. Amplification and a concrete marked loss

Use a linear order of k modules, each independently chosen from the quartet, oriented transitively between modules. Every module is strong, so the strong components of the core J recover the ordered k-tuple. Wrap in the triangle J→u→v→J. The whole tournament is strong and every core outdegree is between 2 and 7k−1, whereas u has score 1 and v score 7k. Thus an unmarked isomorphism recovers the core and cannot conflate choices. Every score list agrees, and the full indexed profile agrees by substitution. This yields at least 4^k different isomorphism classes on 7k+2, a per-vertex rate of 4^(1/7) along this family rather than 2^(1/5) for the two-choice amplifier.

In fact a small **additional** marked bank recovers the multiset of chosen seeds, though not their order. Remove the two known outer vertices' triangle participations (each equals 7k), and subtract one from each remaining vertex count for the unique wrapper triangle through it. The number of core vertices participating in exactly two internal triangles is the number of non-556 modules. The number in exactly seven is the total of 556 and 697 modules. This recovers both counts. A directed 6-cycle either lies in one module or uses u,v and an internal directed path on four vertices in J. The latter count is independent of the choices: it equals the forced-first-three-adjacencies read of J divided by (7k−4)!. The internal term is 16k minus the number of 1192 modules. Thus 6-cycles recover that count and the remaining count is 1193. The refinement gives exact multinomial layers inside the explicit family; it is not an assertion that this bank classifies all tournaments.

## Replay instructions

Enumerate all 2^binom(n,2) masks, visit one representative per orbit by marking every relabeling and its complement, then use a permutation loop to compute G_H. A subset S is a nontrivial module iff for every vertex outside S the bitmask of its outneighbors in S is zero or S. For the distance matrix enumerate every relabeling of the target and minimize the popcount of its XOR with the source. In symbols, these are the three central loops:
```js
const edge=(m,i,j)=>((m>>>idx[i][j])&1)^+(i>j); // i!=j
for (const p of perms) {
  let q=0,z=0;
  for(let i=0;i<pairs.length;i++){
    const [a,b]=pairs[i]; q|=edge(m,p[a],p[b])<<i;
  }
  seen[q]=seen[allBits^q]=1;
  for(let i=0;i<n-1;i++)z|=edge(m,p[i],p[i+1])<<i;
  histogram[z]++;
}
```
Start seen and histogram at zero (histogram anew for each unvisited m). Loop masks in increasing order. Use n! permutations and list pairs i<j lexicographically. Counting each directed cycle by its unique minimal first vertex verifies the displayed odd- and even-cycle counts; test both triangle masks for disjointness to count C33. The finite census is not an assertion of the largest possible fiber beyond order seven or of universal interval coverage in Chan–Pak.
