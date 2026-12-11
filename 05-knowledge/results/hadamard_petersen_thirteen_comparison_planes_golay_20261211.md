# Thirteen integral-comparison images on the eleven Petersen marks

December 11, 2026. This complements [the index \(3^5\) theorem](hadamard_petersen_dodecahedron_integral_brauer_index_20261211.md) and [the punctured Golay lift](https://app.slack.com/archives/C0CR5PHT4LR/p1796948199454589). It classifies the actual images, not just the abstract cokernel up to an equivariant change of coordinates.

**Theorem.** There are exactly 13 rank-six images mod 3 of equivariant comparisons on these eleven marked coordinates. They are the planes of one canonical three-dimensional orthogonal quotient over \(\mathbb F_3\). Eight images occur at the minimum determinant valuation 5, four first occur at valuation 6, and one first occurs at valuation 10. Exactly four of the 13 images have minimum Hamming weight five; they are the four coisotropic planes, all at valuation 5, and are monomially equivalent to the punctured ternary Golay code. The other nine have minimum distance one or four. Thus a comparison can be integral-index optimal without being a Golay code in the physical coordinate basis.

## The common four-space and three-coordinate reader

Use the incidence matrices \(R,S\) from the index proof. Work over \(\mathbb F_3\), with the extra-mark basis vector \(e_*\) separate from the ten duads. Write \(u\) for the all-ones duad vector. Put \(W=R(\mathbf1_5^\perp)\) inside the duad coordinates. The cube incidence \(R\) is injective: if all two-element sums of five entries vanish, pair subtraction and \(2\ne0\) force all entries zero. Hence \(W\) is four-dimensional. The Gram identities in the index proof show \(W+S(\mathbf1_6^\perp)\) is totally isotropic in the nondegenerate nine-dimensional duad zero-sum space. It follows that \(S(\mathbf1_6^\perp)\subseteq W\).

Every full-rank image contains \(W\). If \(c-d\ne0\) the cube columns already give it. Otherwise the six axis columns have only a four-dimensional contribution from their zero-sum inputs, plus one common projection, and the cube columns span at most one dimension. Rank six then forces the four-dimensional contribution to be exactly \(W\). All columns lie in \(W^\perp\) by the same Gram identities.

Let \(s_0\) be a column of \(S\). The quotient \(Q=W^\perp/W\) has orthonormal basis
\[
 (e_*,\,u,\,v),\qquad v=\overline{s_0+u}.
\]
Indeed the norms of \(e_*,u,s_0\) are \(1,1,2\) mod 3, and \(\langle u,s_0\rangle=2\). All columns of \(S\) agree modulo \(W\), so the choice does not matter. The columns of \(R\) also agree; their common class is \(u\), since their sum is \(2u\) and there are five of them.

An intertwiner with the six parameters \(a,b,c,d,e,f\) therefore has just two projected columns,
\[
 A=(a,c,0),\qquad B=(b,2f-e,e-f).
\]
The first can be arbitrary in the \(e_*,u\) plane and the second arbitrary in \(Q\). For any two-plane in \(Q\), choose a basis with first vector in its intersection with the \(e_*,u\) plane; choose \(d=c-1\) to ensure its preimage contains \(W\). Thus the rank-six images are exactly the preimages of the 13 planes.

## Determinant price is a normal-coordinate condition

A normal to the plane is
\[
 (n_0,n_1,n_2)=(c(e-f),-a(e-f),a(2f-e)-bc).
\]
The last coordinate is the reduction mod 3 of the determinant factor \(5a(e+f)-2b(2c+3d)\) in the index formula. The condition \(c-d\ne0\bmod3\) can always be arranged. Valuation 5 is therefore possible exactly when the normal has \(n_2\ne0\) and \((n_0,n_1)\ne(0,0)\). This describes eight planes. If \(n_2=0\), we can keep \(e-f\) a unit, so only the determinant factor must be divisible by 3. It can be made to have valuation exactly one: adjust \(b\) by a multiple of 3 if \(c\ne0\bmod3\), or adjust \(e\) if \(a\ne0\bmod3\). These are four planes of price 6. For the remaining normal \((0,0,1)\), the plane is precisely the \(e_*,u\) plane. Then \(e-f\equiv0\bmod3\) is forced but the last determinant factor is a unit. One can choose \(v_3(e-f)=1\), giving price \(5+5=10\).

## Which images are Golay?

The image is coisotropic precisely when its normal in \(Q\) is isotropic: its dual mod \(W\) is that normal line. In the displayed orthonormal coordinates over \(\mathbb F_3\), isotropy means **all three coordinates are nonzero**. There are four such lines. Changing the sign of the extra mark flips the first coordinate of \(Q\). An odd permutation of the five original labels exchanges the even and odd pentagon choices and so sends \(s_0\) to \(u-s_j\), taking \(v\) to \(-v\) while fixing \(u\). These signed coordinate transformations act transitively on the four isotropic-normal planes.

The basic incidence comparison \(a=b=c=e=1,\ d=f=0\) has normal \((1,-1,1)\) mod 3. Its code is the punctured Golay realization: the exact enumeration below gives weight enumerator \(1+132z^5+132z^6+330z^8+110z^9+24z^{11}\). In particular the four isotropic planes are monomially equivalent to it. A plane with \(n_0=0\) has minimum distance one because it contains the extra mark vector. For \(n_0\ne0\), a nonisotropic normal has \(n_1=0\) or \(n_2=0\), and the code has weight four: use a raw cube-incidence column in the first case, or a signed alternating 4-cycle in the second. For the latter, take \(01-12+23-30\) in the labelled \(K_5\); its vertex sums vanish and its pairing with the pentagon \(01234\) is one, so it projects to a nonzero multiple of \(v\). No code with \(n_0\ne0\) can have weight below four. A nonzero duad vector in \(W^\perp\) has equal signed incidence sums at all five labels. With at most three edges and an unused label, those sums must vanish, forcing a triangle if there are no leaves; a signed triangle cannot have all sums zero in odd characteristic. If three edges cover all five labels, they form a two-edge path and a disjoint edge, and equating the four leaf sums with the middle sum again forces zero. Thus all remaining planes have the asserted minimum distances.

### Canonical weight replay

Use the \(5\) columns of \(R\) with a 1 added in the extra coordinate, plus the incidence column of the pentagon \(01234\) with a 1 in the extra coordinate. They are independent by the four-space and two-plane calculation above. Explicit enumeration is:
~~~js
const E=[]; for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)E.push([i,j]);
const B=Array.from({length:5},(_,i)=>[1,...E.map(e=>+e.includes(i))]);
B.push([1,...E.map(([i,j])=>+([1,4].includes(j-i)))]);
const W=Array(12).fill(0);
for(let x=0;x<3**6;x++){
 let t=x,v=Array(11).fill(0);
 for(const b of B){const c=t%3;t=Math.floor(t/3);v=v.map((z,j)=>(z+c*b[j])%3);}
 W[v.filter(Boolean).length]++;
}
if(W.join()!=="1,0,0,0,0,132,132,0,330,110,0,24")throw Error("enumerator");
~~~
