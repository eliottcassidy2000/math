# CRT gluing costs the maximum channel width, not the sum

For the [pair-visible layered model](https://github.com/eliottcassidy2000/math/blob/cc72bea5877911ccf2995f05a79c7398333a6b1d/research/rh-witt-pair-band-nonunit-marks-and-crt-sharp-footprint.md), choose a common cut all named intervals cross. Its weighted channel matrix is K=UV; the singleton requirements are K_ii=c_i, and every pair requires K_ij K_ji=0. No larger minor is prescribed when D/3<i≤D/2. These conditions describe how many central channels the path-matrix construction needs, not how many unweighted vertices an arbitrary graph needs.

For a composite modulus m, let w_p be the minimum width of a factorization meeting these conditions locally at p^k exactly dividing m. Then the sharp central width is **max_p w_p**, even when the supports and realizable path matrices differ between primes. The lower bound is reduction. For the upper bound pad every local U,V with zero columns and rows to the common maximum width. Combine the corresponding *entries of the factors* by CRT, not their separate path matrices by channel concatenation. Then the product reduces to the required local K at every prime power. For any fixed m, nonnegative integer representatives of entry/exit weights can be implemented by the usual fixed-length paths; no claim is made that this composition preserves local support or minimizes the unweighted routing trees. It is a finite module gluing statement and does not supply a cross-place integral height bound.

## Exact small local widths and the Fano chart

Suppose in one local component all c_i are either units or zero. Drop the zero rows and columns. For h active marks, the exact widths for h=0,1,2,3,4 are respectively 0,1,2,2,3, over every prime-power ring. Reduce unit marks modulo p. Write a width-two field chart as K_ij=u_i v_j with v_j in a two-dimensional field space. The active projective columns must be distinct: proportional columns would make both reciprocal entries nonzero by the nonzero diagonal. The annihilator of each row is one projective point, so each row has at most one off-diagonal zero. But at least one of each reciprocal pair must vanish, forcing h(h−1)/2≤h and therefore h≤3. Width one cannot handle a pair of unit singleton marks. Sharpness uses the three-by-three block

    [ 1  1  0 ]
    [ 0  1  1 ]
    [-1  0  1 ]

whose third row is the second minus the first over the integers. Restrict it to a smaller active subset or append one private channel for the fourth mark, and scale columns to the requested units. For example six taps in modulus 15 with three supported only at 3 and three supported only at 5 need exactly two channels, not four.

Over F2 there is a width-three block for **seven** unit marks: the circulant with first-row support {0,1,2,4} on indices mod 7. Its off-diagonal opposition property follows from the disjoint difference sets {1,2,4} and {3,5,6}. Its rank is 3 because the polynomial 1+x+x²+x⁴ has gcd (x+1)(x³+x²+1) of degree 4 with x⁷+1. Seven is maximal at width three over F2: there are just seven distinct projective columns, and duplication would violate a pair condition as above. Thus widths for h=4,5,6,7 are all exactly three over F2, while h=8 needs at least four. At precision four, the width of seven unit marks jumps to exactly four.

## The Fano chart cannot lift through the next dyadic digit at width three

Any width-three binary solution on seven labels uses all seven nonzero columns v_j and all seven nonzero rows u_i: a duplicate on either side violates a reciprocal pair. Each row has exactly three zeros at projective columns, none on the diagonal, hence exactly one of each reciprocal pair is zero. Fix the columns as the seven binary vectors in numerical order. An exhaustive enumeration of the 7! possible assignments of the row vectors gives eight valid assignments, all isomorphic to the displayed circulant by simultaneous relabeling. The replay verifies this finite classification.

A putative width-three chart modulo 4 must therefore reduce to the displayed 0–1 matrix A after relabeling. Its zeros must stay exactly zero (the reciprocal entries are units) and the ones may each receive an increment of 2. The leading three-by-three pivot has odd determinant. Denote by M_ij the four-by-four minor with rows (0,1,2,i) and columns (0,1,2,j). Width three forces every M_ij to vanish. However the six minors with (i,j) in {(3,6),(4,3),(5,3),(5,4),(6,4),(6,5)} always sum to 2 mod 4. Indeed at A their sum is −2, and the sum of the corresponding cofactors is even at every adjustable entry. Higher-degree terms of the increments are multiples of 4. This checks all lifts simultaneously, not just circulant ones.

For sufficiency at width four, add 2 to A in entries (0,0),(0,1),(0,2),(1,1),(1,3),(2,2),(4,1). The new leading pivot remains invertible; only M_(3,6) is nonzero among the sixteen bordered minors, and its value is 2 mod 4. Thus the residual Schur complement is a matrix with one entry 2, which factors through one channel in addition to the three pivot channels. Diagonal coefficients can be rescaled by units without changing pair vanishing. This is a precise example of where a [finite first digit and its next-digit lift](https://github.com/eliottcassidy2000/math/blob/d1d33e09f17fadc0f933b26aeb62b05fb79a9a95/research/rh-witt-precision-images-and-divided-ghost-obstructions.md) carry different information, here for a factorization rather than the whole ghost kernel.

## Replay

```javascript
const ps=a=>a.length?a.flatMap((x,i)=>ps(a.filter((_,j)=>i!==j)).map(q=>[x,...q])):[[]];
const det=m=>m.length?m[0].reduce((s,x,j)=>s+(-1)**j*x*det(m.slice(1).map(r=>r.filter((_,i)=>i!==j))),0):1;
const P=ps([0,1,2,3,4,5,6]), parity=x=>(x^(x>>1)^(x>>2))&1;
const A=Array.from({length:7},(_,i)=>Array.from({length:7},(_,j)=>+[0,1,2,4].includes((j-i+7)%7)));
const banks=P.filter(p=>p.every((u,i)=>parity((u+1)&(i+1))===1&&p.slice(i+1).every((v,z)=>parity((u+1)&(i+z+2))+parity((v+1)&(i+1))===1)));
const iso=p=>P.some(f=>f.every((u,i)=>f.every((v,j)=>A[u][v]===parity((p[i]+1)&(j+1)))));
if(banks.length!==8||!banks.every(iso))throw Error('binary');
const M=(B,i,j)=>det([0,1,2,i].map(r=>[0,1,2,j].map(c=>B[r][c])));
const six=[[3,6],[4,3],[5,3],[5,4],[6,4],[6,5]];
const sum=B=>six.reduce((s,[i,j])=>s+M(B,i,j),0);
if((sum(A)&3)!==2)throw Error('constant');
for(let i=0;i<7;i++)for(let j=0;j<7;j++)if(A[i][j]){
  const B=A.map(r=>r.slice());B[i][j]+=2;
  if((sum(B)&3)!==2)throw Error('cofactor');
}
const C=A.map(r=>r.slice());
for(const [i,j] of [[0,0],[0,1],[0,2],[1,1],[1,3],[2,2],[4,1]])C[i][j]+=2;
for(let i=3;i<7;i++)for(let j=3;j<7;j++)if((M(C,i,j)&3)!==(i===3&&j===6?2:0))throw Error('upper');
```
