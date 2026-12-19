# Paley seam holonomy with permuted shores

The [block-preserving cycle-offset test](https://github.com/eliottcassidy2000/math/blob/34ddd35cf9cca9d8b20ad095da1f081476b2bcbc/research/euler-chan-pak-paley-block-cycle-offset-veto.md) detects multiplier-two symmetry when each shore is fixed. A nonzero offset does not necessarily remove the factor of three: a shore permutation can carry the nonzero holonomy around unchanged. This note gives the exact permutation-aware test and a 21-vertex family whose full automorphism group can be computed without counting Hamilton paths.

## Exact test for a permutation and multiplier

Fix the shore partition, simultaneous rotation, and difference masks S_ij⊆F₇. For each nonconstant seam let m_ij be its center and S⁰_ij=S_ij−m_ij its centered mask. To realize a chosen shore permutation σ with common coordinate multiplier λ, the internal skew sets and uniform cross directions must match under those operations. For each nonconstant seam the conditions are
```
S⁰_(σi,σj)=λ S⁰_ij,
b_j−b_i=m_(σi,σj)−λ m_ij .
```
Indeed the new difference is λ times the old difference plus b_j−b_i. The second set of equations is solvable iff its right side sums to zero around every seam cycle. Equivalently, the holonomy class of the centered seams is fixed by σ up to the multiplier λ. If the seam graph has c components, every allowed pair (σ,λ) has exactly 7^c choices of offsets. This tests the affine normalizer of the named diagonal rotation. On a connected seam chart it also tests every block-set-preserving automorphism when every internal automorphism is affine: a nonconstant seam forces equal multipliers on its two sides, so all are common.

## A nonzero holonomy can keep the factor of three

Take three copies of the Paley seven-tournament, with indices i mod 3 and internal differences {1,2,4}. In the ordered direction i→i+1 make the allowed difference mask the singleton {c_i}; its reverse is the dictated six-element mask. Set h=c_0+c_1+c_2 in F₇. The tournament is strong because all shores are internally strong and every intershore pair has arrows in both directions.

The shores are intrinsic. Two vertices on the same shore have exactly six common outneighbors: one inside (the six ordered differences in {1,2,4} are distinct), none on the next shore, and five on the previous shore. Two vertices on different shores have at most five common outneighbors: for consecutive shores i,i+1 at most three in i and at most one in each of the other two. Thus the pairs with six common outneighbors are exactly the within-shore pairs. Any automorphism therefore permutes these shores, and the one-versus-six mask cardinalities force a cyclic permutation. The Paley seven-tournament has precisely affine internal automorphisms with square multipliers, as in the finite chart check of the linked note. Hence the permutation-aware test gives the **full** group here.

For every cyclic permutation σ, the seam cycle runs over the same ordered sum h. The test is exactly (1−λ)h=0. At h=0 one can shift origins to set every c_i=0; all common square multipliers and all cyclic shore permutations are allowed, independently. The full group is then
```
(C₇ ⋊ C₃) × C₃,  of order 63.
```
At h≠0 the multiplier must be one, but every cyclic shore permutation still lifts. The full group has order 21 and is cyclic: the lifts now commute with simultaneous rotations, and one lift of the shore generator can be adjusted by a common translation to make its cube the identity (three is invertible modulo seven).

Thus every count in this family is divisible by 21, even though at nonzero h there is no block-preserving multiplier-two symmetry. A cycle offset can destroy the internal affine multiplier without removing the external rotation of the shores. This is a symmetry veto for a proposed prime cofactor, not a primality or coverage theorem.


## Exactly three classes, and their mirror counts

By a change of origins set all three c_i equal to c=h/3. Since intrinsic shores can only be cyclically permuted, an isomorphism sends h to λh with λ a square, and the coefficient test shows this is sufficient. Thus there are exactly three isomorphism classes: h=0, h in the nonzero squares, and h in their complement. All are self-converse, with involution (i,x)↦(−i,−x) in the constant-center charts. Inner differences reverse, while the old singleton arc becomes the required reversed singleton arc at the opposite ordered seam. The only fixed vertex is (0,0).

The involution conjugates simultaneous translations and cyclic shore rotation to their inverses. At h=0 it also commutes with the common square-multiplier subgroup. Consequently its centralizer in the ordinary automorphism group has size three at h=0 and one otherwise. The [half-path and centralizer formula](https://github.com/eliottcassidy2000/math/blob/831a716d0d68ac37f3315d32fe2a67f81594d460/research/chan-pak-converse-folding-arbitrary-tournament-symmetry.md) yields:
```
c      h-type        literal mirror paths     fixed ordinary-automorphism classes
0      zero                   5740815                           1913605
3      square                 5743171                           5743171
1      nonsquare              5740283                           5740283
```
Exact replay below chooses one representative from each of the ten nonfixed mirror pairs; at the end only the arc into the fixed middle is still to be tested.
```js
function fold(c){
 const md=x=>(x+28)%7;
 const bits=Array(21).fill(0), mirror=i=>7*((3-(i/7|0))%3)+md(-(i%7));
 for(let i=0;i<21;i++)for(let j=0;j<21;j++)if(i!==j){
  const a=i/7|0,b=j/7|0,x=i%7,y=j%7;
  const ok=a===b?[1,2,4].includes(md(y-x)):b===(a+1)%3?md(y-x)===c:md(x-y)!==c;
  if(ok)bits[i]|=1<<j;
 }
 const pairs=[];let fixed=-1;
 for(let i=0;i<21;i++){const j=mirror(i);if(i<j)pairs.push([i,j]);else if(i===j)fixed=i;}
 const n=pairs.length,B=1<<n,D=new Float64Array(B*n*2);
 for(let i=0;i<n;i++)for(let a=0;a<2;a++)D[((1<<i)*n+i)*2+a]=1;
 for(let m=1;m<B;m++)for(let i=0;i<n;i++)if(m>>i&1)for(let a=0;a<2;a++){
  const v=D[(m*n+i)*2+a];if(!v)continue;
  for(let j=0;j<n;j++)if(!(m>>j&1))for(let b=0;b<2;b++)
   if(bits[pairs[i][a]]>>pairs[j][b]&1)D[((m|1<<j)*n+j)*2+b]+=v;
 }
 let F=0;for(let i=0;i<n;i++)for(let a=0;a<2;a++)if(bits[pairs[i][a]]>>fixed&1)F+=D[((B-1)*n+i)*2+a];
 return F;
}
if([0,3,1].map(fold).join()!=="5740815,5743171,5740283")throw Error("fold");
```
