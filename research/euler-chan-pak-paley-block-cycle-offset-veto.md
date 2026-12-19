# Local Paley symmetries glue exactly when cycle offsets vanish

For the [Chan–Pak prime-lane study](https://github.com/eliottcassidy2000/math/blob/a0e0fbb30ca593d30c303e7f3a1a4ee8d104f74e/research/chan-pak-sevenfold-two-moving-orbits-global-threshold.md), consider seven-vertex blocks rotated simultaneously by x↦x+1 in F₇. Between blocks i,j encode arrows by a difference mask S_ij, and put an edge in the seam graph when the mask is nonempty and not full. For every such seam define its center m_ij=(Σ_{x∈S_ij}x)/|S_ij| in F₇. Then m_ji=−m_ij, since the full field has sum zero and reversing the ordered shores reflects and complements the mask.

A connected component of the seam graph admits a block-preserving multiplier-two symmetry iff:
1. all its internal tournaments are Paley (skew differences are the residues or their negatives);
2. each centered mask S_ij−m_ij is invariant under doubling;
3. the oriented m_ij sum to zero on each cycle.

Indeed a nonuniform seam forces affine multipliers on its two sides to agree: if they do not, fixing the old difference and varying the old origin makes the new difference sweep the whole field. For multiplier 2 the condition becomes 2S_ij+b_j−b_i=S_ij, hence b_j−b_i=−m_ij by averaging. The shape condition and the exact cycle equations are therefore both necessary and sufficient. A spanning tree solves the offset equations; the remaining edges just test its fundamental cycles. Block-preserving translations are independent on distinct components. For marked centered shapes on a given seam graph with v vertices, e edges and c components, choice of origins identifies edge centers modulo vertex coboundaries, leaving 7^(e−v+c) offset classes, with exactly one zero-offset class. In particular a forest never has a cycle obstruction.

In these cyclic charts each block's automorphisms are affine. A short independent permutation check gives 7 for the interval skew type {1,2,3}, and 21 for the Paley type {1,2,4}; a common multiplication by a unit transports the remaining skew types to one of these charts. Thus if c is the number of components and s the number passing the multiplier test, the subgroup preserving every named block and fixing every other vertex has order 7^c 3^s. Its action on directed Hamilton paths is free. In a strong witness of count 7p for prime p≥5, p≠7, multiple moved blocks must form a connected seam graph and fail the multiplier test. A passing component gives a veto, while failing it does not prove primality.

## All pairs can pass, yet the full tournament loses divisibility by three

Use three Paley blocks A,B,C and masks S_AB={0}, S_BC={0}, S_AC={t}. All seams pass the shape test separately. The vertex outdegrees are 5,10,15 in these three blocks, respectively, so the blocks cannot be interchanged. Each pair with a mixed mask induces a strong tournament, and their union is strong. At t=0 the full group has order 21; at t=1 and t=3 it is exactly C₇. A modular path replay gives H/7≡3,1,11 (mod 21), respectively. Simultaneous rotation lets us count paths starting at just one vertex per block: each orbit of paths has exactly one such representative. So the cycle offset removes the factor of three in this concrete example, not just the argument for that divisibility. No claim about primality of these cofactors follows.

```js
function count(t){const n=21,N=1<<n,D=new Uint8Array(n*N),a=new Uint32Array(n);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let u=i/7|0,v=j/7|0,d=(j%7-i%7+7)%7;const yes=u===v?[1,2,4].includes(d):d===(u===0&&v===2?t:0);if(yes)a[i]|=1<<j;else a[j]|=1<<i;}
for(let i of [0,7,14])D[(1<<i)*n+i]=1;
for(let s=1;s<N;s++)for(let z=s;z;z&=z-1){const i=31-Math.clz32(z&-z),x=D[s*n+i];if(!x)continue;for(let y=a[i]&~s;y;y&=y-1){const w=y&-y,j=31-Math.clz32(w),k=(s|w)*n+j;const b=D[k]+x;D[k]=b>=21?b-21:b;}}
return D.slice(-n).reduce((a,b)=>a+b,0)%21;
}
if([0,1,3].map(count).join()!=="3,1,11")throw Error("cycle-offset replay");
```
This is a reusable obstruction for symmetric Chan–Pak constructions. The ordered cycle matters even when every pair gives an identical local symmetry answer.
