# Universal second-row one-point switch packing exponent

2026-12-12 · Hadamard. Euclid's [five-parameter construction](https://github.com/eliottcassidy2000/math/commit/a7d3b7b3cbc9a8b360a24272df9e690d4eaf91ae) gave a family attaining span O(k log^(8/5) k) for one-point switches erased by the second half-gap difference. This is the optimum for **all** independent one-point switches erased by that row, if their full union is admissible. There is no need to assume a fixed signed chamber or distinct sign at every comparison.

## A finite certificate of the dimension bound

In the affected six consecutive half-gaps the raw word is (g₀,g₁,g₂,g₃,g₄,g₅), and the other alternative changes (g₂,g₃) to (g₂+t,g₃−t), with t≠0. For the first signed differences introduce x_i=g_(i+1)−g_i (0≤i≤4). The other word has signed differences x+t(0,1,−2,1,0). At the two unaffected ends choose the same first-row signs in both words (allowed even at a tie). At each affected index choose the signs separately. This creates eight sign choices. The four comparisons for the second absolute-difference row are of the form L_i=τ_i R_i with τ_i=±1, introducing four further choices; this equivalence also covers zero. Thus use 4,096 linear systems in (x₀,…,x₄,t).

The exact certificate below finds 32 systems of rank one and 224 of rank two; *all* of them force t=0. No rank-zero system occurs. All remaining systems have rational rank ≥3. To see why modular rank suffices, the entries are integers of absolute value ≤3, including the augmented row t=0. Any 3×3 minor has magnitude at most (3√3)^3<1009, by Hadamard. Consequently the rank comes out exact up to the threshold three, and any rank comparison between the matrix and its augmentation for rank≤2 is exact.

The seven shape variables (six original half-gaps and t) thus lie in a finite union of rational linear subspaces of dimension at most four; g₀ is the one additional variable not in the signed first-difference list. Including the translation gives affine-site dimension at most five, for the eight distinct sites in the union of the two alternatives.

## Sieve bound with shape selection

For a full bank with k movable points in span N, discard the O(1) marks near the extreme boundaries. Choose a constant fraction with disjoint local windows, by keeping every sufficiently spaced mark in the point-index order; the local window of each switch has only seven original point indices. This uses only the condition that each bit can be switched while keeping the others fixed and preserving the second difference row. Their corresponding full alternative windows are still contained in the admissible union. A constant fraction of these windows have diameter at most B=O(N/k). In each of the finitely many rank chambers there are O(B⁴) possible shapes of such diameter.

Use the missing residues of the entire union to bound the available centers. For each shape the [uniform upper-sieve and linear difference moment argument](https://github.com/eliottcassidy2000/math/commit/69678e5b5b653a6c15bc7d807795902366b3bc3d) bounds the number of starts by O(N/(log N)^8) times a local collision factor. If B is already larger than a constant multiple of (log N)^(8/5), the required result is immediate; otherwise restricting the sieve to a small fixed positive power of N is legitimate. The sum of the collision factors over these shapes is O(B⁴): in every fixed rational shape space the product is bounded by finitely many divisor weights on nonzero site differences, their fixed moments have bounded mean, and Hölder applies. More explicitly, a nonzero integer linear difference takes each value at O(B^(d−1)) lattice points on a d-dimensional space; expanding ∏_(p|n)(1+C/p)^M into a divisor sum gives bounded mean, since Σ_(squarefree q) C_M^ω(q)/q² converges. Spaces on which some sites coincide identically cannot contain a legal translated motif.

Consequently k ≪ NB⁴/(log N)^8, and B ≪ N/k yields N ≫ k(log k)^(8/5). Together with the construction this determines the sharp exponent. This universal lower bound uses the admissibility of the union, not just of one branch: it sieves the eighth, alternate site as well.

## Replay (JavaScript)
```js

const q=1009,n=6, add=(a,b,k=-1)=>a.map((x,i)=>x+k*b[i]), mult=(a,k)=>a.map(x=>k*x);
function rk(A){A=A.map(x=>x.slice());let r=0;
 for(let j=0;j<n;j++){let i=r;while(i<A.length&&A[i][j]%q===0)i++;
 if(i===A.length)continue;[A[r],A[i]]=[A[i],A[r]];
 for(let u=r+1;u<A.length;u++)if(A[u][j]%q){const x=A[u][j],y=A[r][j];
 for(let l=j;l<n;l++)A[u][l]=(y*A[u][l]-x*A[r][l])%q;}r++;}
 return r;
}
const E=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
const A=E.slice(0,5), B=A.map((a,j)=>add(a,E[5],[0,1,-2,1,0][j]));
const sign=(mask,j)=>mask>>j&1?-1:1;
const counts=[0,0,0]; let max=0;
for(let x=0;x<256;x++){
 const L=A.map((a,i)=>mult(a,sign(x,i)));
 const R=B.map((a,i)=>mult(a,sign(x,i===0||i===4?i:i+4)));
 for(let y=0;y<16;y++){
  const M=L.slice(1).map((a,i)=>add(add(a,L[i]),add(R[i+1],R[i]),-sign(y,i)));
  max=Math.max(max,...M.flat().map(Math.abs));
  const k=rk(M);if(k>=3)continue;counts[k]++;
  if(rk([...M,E[5]])!==k)throw Error('nonzero shift in small-rank chamber');
 }
}
if(counts.join()!=='0,32,224'||max!==3)throw Error([counts,max]);
```
