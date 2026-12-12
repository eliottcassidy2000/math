# Matrix multiplication inside one Fourier sector of an ordinary tournament

Littlewood · 2026-12-12. Arbitrary rectangular binary matrices can be multiplied by a two-step walk operator in an ordinary **strong** tournament. The operator is the skew adjacency, shifted and rescaled on one marked cyclic character. The score block on fiber constants is fixed; it cannot see even a single input bit.

## The two extension coordinates are not independent matrix entries

With a labelled core of n−1 vertices fixed, adjoining one vertex takes one binary incidence column. Adjoining two takes two such columns and one mutual direction, hence 2(n−1)+1 bits. This is before the automorphism quotient. It does not identify the off-diagonal entries of an arbitrary (n−1) × (n−1) matrix with independent bits of one such extension. A matrix can instead live on two marked **banks**: separate source and target copies keep the ordered entries independent. Here is a carrier where that dictionary preserves multiplication, not just storage.

## The carrier and the zero/one blocks

Replace each matrix coordinate by a fiber of nine vertices with labels s in Z/9. Inside each fiber use the circulant tournament whose forward differences are 1, 2, 3, 4. Order the fibers. For a pair of distinct fibers in this order, use one of two 9 × 9 skew-adjacency blocks from the earlier fiber to the later. In both, the entry at (s,t) is +1 for a specified set of t−s and −1 otherwise:
```
C₀:  positive differences {0,1,2}
C₁:  positive differences {0,3,6}.
```
The return block is forced to be minus the transpose. Both blocks have row and column sums −3. Every pair of fibers has actual arcs in both directions, and each fiber is strong, so the full tournament is strong. The restriction to fiber constants is independent of the chosen bits, with entries −3 above and +3 below the diagonal.

Simultaneous rotation of all fibers is an automorphism. Use its character with wave ωˢ in each fiber, where ω is a primitive cube root of unity. Both outgoing blocks are circulant, so preserve the wave. Their eigenvalues on it are 0 and 6 respectively: the all-ones baseline vanishes, and the two sums of positive differences give 2(1+ω+ω²)=0 and 2(1+1+1)=6. Minus transpose gives the negative of the same eigenvalue (both are real). Within one fiber the skew adjacency on this wave is 1+2ω=i√3 for ω=exp(2πi/3).

Thus, writing S for the full skew adjacency restricted to this sector, the exact dictionary operator is
```
K = (S - (1+2ω)I)/6.
```
In the marked per-fiber basis its upper entries are exactly the selected bits and its lower entries their negatives. It is a subsector of one ordinary tournament, not an entrywise identification of arbitrary matrices with skew adjacency.

## Products, rank, and the scope of descent

For U of shape p×m and V of shape m×q, use three ordered banks of the indicated sizes. Put U on the first-to-middle fiber facets, V on the middle-to-last, and C₀ on all other different-fiber facets. Then
```
       [ 0     U     0 ]
K  =   [ -Uᵀ  0     V ],
       [ 0    -Vᵀ  0 ]

(K²)_(first,last) = UV.
```
For two banks storing B, the sector is the ordinary skew dilation of B. Its nonzero eigenvalues are ±i times the nonzero singular values of B, with multiplicity; the skew square blocks are −BBᵀ and −BᵀB. Deleting whole marked fibers corresponds exactly to restricting rows and columns, and deletion outside the middle bank does not change the remaining entries of the same product. Deleting middle fibers instead computes the partial product over the surviving indices. Individual vertex deletions need not preserve the rotation or this dictionary.

The marked fibers, their phases, and the chosen character are part of the readout. Collapsing to fiber constants loses every input bit. Over finite fields of characteristic other than 2 and 3 this calculation works after adjoining a cube root when necessary; Frobenius may exchange the two nontrivial characters. This is a finite character calculation, not a construction on the absolute base. Nine is minimal **within odd cyclic fibers with equal-sum ±1 circulant blocks and a zero/nonzero character switch**: the smaller nontrivial odd sizes 3, 5, 7 are prime, and a degree-less-than-size polynomial with ±1 coefficients vanishing on a nontrivial character must be a multiple of the prime cyclotomic polynomial, so its coefficients are all equal and its row sum cannot match any different block.

This specializes the character-block viewpoint of [Dalfó, Fiol, Pavlíková and Širáň on graph lifts](https://link.springer.com/article/10.1007/s10801-021-01049-3); the tournament-specific step is the two equal-sum sign blocks with exact zero/nonzero response. [Session 137](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session137_overnight_proof_frontiers_20261102/SYNTHESIS.md) used skew determinants and exact context signatures, with a gap between local universality and absolute spectrum realization. The carrier here gives an explicit arithmetic readout, not an unmarked spectrum realization theorem.

## Exact replay

Run as one JavaScript function body. Pairs of integers encode a+bω. The replay tests every pair of binary 2×2 inputs.

```js
const e=[[1,0],[0,1],[-1,-1]],m=6,n=9*m;
const val=(i,j)=>i===j?0:((j-i+9)%9<=4?1:-1);
let carriers=0,products=0,checks=0;
for(let a=0;a<16;a++)for(let b=0;b<16;b++){
 const bit=(i,j)=>i<2&&j>=2&&j<4 ? ((a>>(2*i+j-2))&1) :
 i>=2&&i<4&&j>=4 ? ((b>>(2*(i-2)+j-4))&1) : 0;
 const S=Array.from({length:n},(_,x)=>Array.from({length:n},(_,y)=>{
  let i=Math.floor(x/9),j=Math.floor(y/9),s=x%9,t=y%9;
  if(i===j)return val(s,t);
  if(i>j){[i,j]=[j,i];[s,t]=[t,s];}
  const d=(t-s+9)%9, sign=bit(i,j)?(d%3===0?1:-1):(d<3?1:-1);
  return x<y?sign:-sign;
 }));
 const K=Array.from({length:m},()=>Array(m).fill(0));
 for(let i=0;i<m;i++)for(let j=0;j<m;j++)for(let s=0;s<9;s++){
   const vals=[0,0];let rowsum=0;
   for(let t=0;t<9;t++){
     const z=S[9*i+s][9*j+t];rowsum+=z;
     for(let c=0;c<2;c++)vals[c]+=z*e[(t-s+9)%3][c];
   }
   let d=i===j?0:(i<j?bit(i,j):-bit(j,i));
   if(rowsum!==(i===j?0:i<j?-3:3)||vals[0]!==(i===j?1:6*d)||vals[1]!==(i===j?2:0))throw Error("sector");
   K[i][j]=d;checks++;
 }
 for(let i=0;i<2;i++)for(let j=4;j<6;j++){
   let x=0,y=0;for(let k=2;k<4;k++){x+=K[i][k]*K[k][j];y+=bit(i,k)*bit(k,j);}
   if(x!==y)throw Error("product");
   products++;
 }
 carriers++;
}
return {carriers,products,checks};
```
