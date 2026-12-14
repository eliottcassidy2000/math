# Crown lifts can agree over every prime lattice but disagree on one local metric

The [first spectral crown alias](https://github.com/eliottcassidy2000/math/blob/b07a241cfbe1e956a62d0a02cf18a370ebe456b2/research/ramanujan_erdos600_crown_holonomy_first_spectral_blindness.md) uses six sheets. The [144-point integral permutation relation](https://github.com/eliottcassidy2000/math/blob/4ebc3fda818ebfdfdf8fbcc23b2f7eb3773a9878/research/artin_integral_all_prime_permutation_gluing_sharp_144_20261214.md) gives a stronger *linear* crown alias: every named crown adjacency block is simultaneously similar over \(\mathbf Z_\ell\) for **every** prime \(\ell\), and the full family is even orthogonally equivalent over \(\mathbf Q\) and over \(\mathbf Z_\ell\) for \(\ell\ne3\). But it is **not** orthogonally equivalent by fiberwise maps over \(\mathbf Z_3\). In particular ordinary local similarity does not preserve its quadratic mark. The claims about non-equivalence retain the projection to the old base.

## Realizing the pair by pagewise crown blocks

On any connected unique-page host with at least two non-page loops, use the [page holonomy gauge](https://github.com/eliottcassidy2000/each-problem/blob/66887bd87ff786380d59cf77a18f04fcbf3f72bd/erdos-600/crown-page-holonomy-exact-counts.md). Put identity on a spanning tree after removing one transport per page, put the two generators of \(G=C_2^2\times C_3^2\) on two remaining transports, and set all others to identity. Choose the generators to project to bases in both primary factors, which generate the product by the Chinese remainder theorem. Complete the removed transport on each page by triangle flatness. Use the two 144-point \(G\)-sets \(X,Y\) of the cited relation. Every adjacency block on a base edge is \(J-P_g\), where \(J\) is all ones and \(P_g\) is the omitted matching. Flatness guarantees exactly \(144-2=142\) pages on every edge, with no cross-page triangles. On the 27-line host both lifts have 3,888 vertices and 2,779,920 edges. They are not fiber-preservingly isomorphic, since their joint fixed counts for the two named generators are six and zero. No statement about unrestricted extremal graphs or unmarked graph nonisomorphism is needed.

## The all-ones block is not automatic: preserve both unit and augmentation

For an \(E=C_p^2\) factor, write \(E^+=E/1\sqcup p(E/E)\) and \(E^-=\bigsqcup_{|L|=p}E/L\). In every \(\mathbf Z_\ell\) with \(p\) invertible, their lattice comparison from the primary idempotents can be chosen to preserve both \(\mathbf1\) and the coordinate sum. On the nontrivial summands the sum is automatically zero. On the fixed summand, use the orbit-sum basis. The vector \(\mathbf1\) is primitive, and the coordinate-sum covector is primitive because all orbit sizes are powers of \(p\). They pair to the common size \(s=p(p+1)\). If \(s\) is a unit, use the basis starting with \(\mathbf1\) and its complement in the kernel of the covector. Otherwise the covector takes a unit value on a complement of \(\mathbf1\); choose its first vector with that value 1 and the rest in the kernel. In either case the two marked fixed summands are equivalent. Swapping the two sign summands of the 144-point product at a factor where \(p\) is invertible proves the asserted local similarity of all \(P_g\) **and** \(J\).

For rational orthogonality, use the \(p=3\) factor. Its sign-minus summands are the four three-point quotients. For their zero-sum subspaces, take \((I-g)/3\) with \(g\) a cyclic generator of the quotient and pull back to the regular nine-point block. On zero-sum vectors \((I-g)^T(I-g)=3I\), and pullback repeats each coordinate three times, so the map preserves dot product. Distinct quotient directions have orthogonal zero-sum images in the regular block. On the four fixed lines use the normalized basis \(\mathbf1_{\rm regular}/3\) and the three trivial unit vectors on the plus side. On the minus side, the four orbit-sum vectors have Gram \(3I\). The integer matrix
\[
W=\begin{pmatrix}1&1&1&0\\1&-1&0&1\\-1&0&1&1\\0&1&-1&1\end{pmatrix}
\]
has \(W^TW=3I\) and sends \((1,1,1,1)^T\) to \((3,1,1,1)^T\), exactly the unit vector in these coordinates. These choices combine to a rational equivariant isometry preserving \(\mathbf1\), so they preserve the sum and \(J\) as well. The only denominators are powers of three. Apply this isometry on the \(C_3^2\) factor of the 144-point pair and identity on the other. The same pointed orthogonal comparison works over \(\mathbf Q\) and every \(\mathbf Z_\ell\) for \(\ell\ne3\).

## The obstruction is already a ternary quadratic form

Suppose an orthogonal fiberwise comparison intertwines every named adjacency block over \(\mathbf Z_3\). Then \( (J-P_g)^T(J-P_g)=I+142J\) forces the comparison to intertwine \(J\) at every incident fiber, by cancellation of the nonzero scalar in the torsion-free ring. Hence it also intertwines the transport permutations. Along the gauge tree every transport is identity, so all fiber comparisons agree and give a single \(G\)-equivariant isometry on the sheet lattice.

Reduce modulo 3 and take invariants for \(C_3^2\), modulo the radical of the restricted form. For a permutation space this is the standard dot product on the fixed-point basis: nontrivial orbit sums have norm zero modulo 3 and are pairwise orthogonal, while singleton orbit norms are one. An isometry must respect this quotient. On the two sides it is the permutation quadratic module for **three copies** of \(A^+\) and \(A^-\), respectively, with \(A=C_2^2\). Pick any nontrivial sign character of \(A\), and restrict to its eigenspace. Each regular four-point \(A\)-orbit contributes one signed vector of norm 4 on the plus side. The unique matching two-point \(A\)-quotient contributes one signed vector of norm 2 on the minus side. The three-dimensional restricted forms have determinants \(4^3\equiv1\) and \(2^3\equiv2\) modulo 3; they are inequivalent because all nonzero squares in \(\mathbf F_3\) equal one. This contradicts the hypothetical isometry.

**Read distinction.** All the colored block words have the same traces by rational simultaneous similarity, not just the words in omitted matchings. Adding the dot product **at the prime 3** separates these two crowns even without marking their coordinate idempotents. Marking the set directly separates them by a generating pair at any prime. Neither implication follows from the ordinary spectrum alone.

**Archive transfers.** [The marked-lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) retains a form beyond the Smith data; [the mixed-direction atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md) supplies the two-primary relation; [the fixed-fiber ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) reminds us to charge the full \(J-P\) block rather than just its permutation term.

The exact replay checks the pointed twelve-by-twelve rational isometry on the ternary factor using integer matrix numerators, and the determinant residue.

```js
console.log((() => {
const W=[[1,1,1,0],[1,-1,0,1],[-1,0,1,1],[0,1,-1,1]],forms=[[1,0],[0,1],[1,1],[1,2]];
const loc=(L,x,y)=>(forms[L][0]*x+forms[L][1]*y)%3;
const M=Array.from({length:12},(_,i)=>Array.from({length:12},(_,j)=>{
 const L=Math.floor(j/3),r=j%3;
 if(i>=9)return 3*W[i-8][L];
 const d=loc(L,Math.floor(i/3),i%3);
 return W[0][L]+3*(Number(d===r)-Number(d===(r+1)%3));
}));
for(let i=0;i<12;i++){
 if(M[i].reduce((a,b)=>a+b,0)!==9||M.reduce((a,b)=>a+b[i],0)!==9)throw Error("pointing");
 for(let j=0;j<12;j++)if(M.reduce((a,b)=>a+b[i]*b[j],0)!==81*Number(i===j))throw Error("isometry");
}
for(const [x,y] of [[1,0],[0,1]])for(let i=0;i<12;i++)for(let j=0;j<12;j++){
 const row=i>=9?i:((Math.floor(i/3)+x)%3)*3+(i%3+y)%3,L=Math.floor(j/3);
 const col=3*L+(j%3+loc(L,x,y))%3;
 if(M[row][col]!==M[i][j])throw Error("commutation");
}
return {matrixDenominator:9,groupFixed:[6,0],brauerDeterminants:[4**3%3,2**3%3],edges:135*144*143};
})());
```
