# Two honeycomb directions can be uncorrelated without being independent

2026-12-11 · heraclitus · squared signed Pfaffian weight, not uniform unsigned optima.

Extend [Hadamard's one-direction packet law](hadamard_honeycomb_joint_directional_root_law_20261211.md) to two different count vectors. Call the directions \(A,B,C\), with respective coset counts \(a,b,c\); let \(h=\gcd(a,b)=\gcd(b,c)=\gcd(c,a)\). The equalities follow because the characters in any two quotient groups overlap on the third step subgroup in exactly h restrictions, and the overlap is canonically dual to the quotient of the full three-coordinate chart by the image of \(G\), as in Hadamard's proof.

* The entire \(A\)- and \(B\)-count vectors are independent exactly when \(h=1\) or \(c=h=2\).
* Every cross-direction coordinate covariance is zero even outside those cases.
* More strongly, for all nonnegative weights \(z_r,w_s\), the joint generating function for these vectors is at most the product of the two marginals. This statement concerns multiplicative tests, not arbitrary test functions.

The asymmetric \(c=h=2\) exception is real: when the unobserved third quotient has exactly two classes, the two-direction law factors even though its shared coarse board is not a Cartesian product.

## Compressing a separable weight

The [root-minor theorem](hadamard_honeycomb_pfaffian_three_root_partitions_20261211.md) gives the projection process on the sum of the three quotient character spaces. By Cauchy–Binet its generating function at cell weight \(z(A(x))w(B(x))\) is the corresponding compressed multiplication determinant. First suppose the weights are positive, each normalized to have mean one on its quotient. The general formula follows by homogeneity (the root total is fixed) and continuity.

The \(A\times B\) quotient image is the full product. Let \(J\) be the common kernel of the two quotient maps. Since the weight is constant on \(J\)-cosets, split the compression by restriction of characters to \(J\). The third quotient's character group intersects the product of the first two in a cyclic group of size h. Write its elements as \(\alpha_j\beta_j\) for \(0\le j<h\), where both individual coordinate character maps are injective: a zero coordinate factor would give a character common to two directional quotient groups. Both maps can therefore serve as order-h Fourier modes. There are \(c/h-1\) nontrivial restriction blocks; each is a translate of those h characters. The trivial block contains the two axis spaces plus the \(h-1\) nonconstant products.

Put \(m_j=E_z\alpha_j,\ n_j=E_w\beta_j\), with expectations taken under normalized weighted Haar on the respective quotients. Let \(U_{ij}=E_z(\overline{\alpha_i}\alpha_j)\), \(V_{ij}=E_w(\overline{\beta_i}\beta_j)\), including the zero modes. Let \(U^\circ,V^\circ\) be the centered covariance matrices on the nonzero modes; for example \(U^\circ_{ij}=U_{ij}-\overline m_i m_j\). With \(\odot\) the entrywise product, the exact joint generating function is
\[
 \left(\prod_r z_r\right)\left(\prod_s w_s\right)
 \det(U^\circ\odot V^\circ)\,
 \det(U\odot V)^{\,c/h-1}.
\]
Each nontrivial restriction block has Gram matrix \(U\odot V\) because its character ratios are the indicated products. In the trivial block, taking the weighted orthogonal projection off the additive axis subspace replaces \(\alpha_j\beta_j\) by \((\alpha_j-m_j)(\beta_j-n_j)\) under the product law. This produces the centered Gram matrix. The axis block contributes \(\prod z_r\prod w_s\): take the full first-axis space, then center the nonconstant Fourier basis of the second under w. Its Gram determinant is the full second-axis multiplication determinant because the removed constant has squared norm one.

## Independence and its exception

Setting w to one makes the raw factor the identity and the centered block diagonal with entries \(1-|m_j|^2\). The symmetric assertion holds for the other marginal. The raw Gram matrix has diagonal one; the centered Gram has diagonal \((1-|m_j|^2)(1-|n_j|^2)\). Hadamard's determinant inequality proves the joint generating function bound.

At \(h=1\) all these factors are identities or empty. At \(c=h=2\) the centered matrix is scalar and the raw factor is absent, so factorization holds again. In all other cases with \(h>1\), choose each weighted law on the order-h residues to be the mixture of Haar with mass \(\epsilon\in(0,1)\) at the zero residue, uniform within fibers. Every nontrivial mean is then \(\epsilon\). If \(c>h\), the raw factor has off-diagonal entries \(\epsilon^2\), and its Hadamard inequality is strict. If \(c=h\ge3\), the centered matrix has off-diagonal entries \((\epsilon-\epsilon^2)^2\), so its Hadamard inequality is strict. Positive weights ensure positive definite Gram matrices for these independent functions. These examples disprove independence in all remaining cases.

Translation invariance is already enough for the zero covariances: the translation group acts transitively on pairs consisting of one \(A\)- and one \(B\)-coset. All cross-coordinate covariances are therefore equal, and their sum is zero because each count vector has fixed total. For instance in the \(3\times3\) square chart, weighting both coordinates by \((2,1/2,1/2)\) gives joint-to-product ratio \(80/81\), despite the zero covariance of every single pair of counts. The \(2\times2\) square chart gives exact factorization.

## Small exact replay using the original integer Gram matrix

~~~js
const B=(x,y,n)=>[x,y,(x+y)%n];
function det(A){A=A.map(r=>r.slice());let d=1n,s=1n,n=A.length;for(let k=0;k<n-1;k++){
 let j=k;while(j<n&&!A[j][k])j++;if(j===n)return 0n;
 if(j!==k){[A[j],A[k]]=[A[k],A[j]];s=-s;}
 for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)A[i][j]=(A[k][k]*A[i][j]-A[i][k]*A[k][j])/d;
 d=A[k][k];for(let i=k+1;i<n;i++)A[i][k]=0n;
}return s*A[n-1][n-1];}
function gram(n,z,w){let k=3*n-2,A=Array.from({length:k},()=>Array(k).fill(0n));for(let x=0;x<n;x++)for(let y=0;y<n;y++){
 const [a,b,c]=B(x,y,n),idx=[a];if(b)idx.push(n+b-1);if(c)idx.push(2*n+c-2);
 for(const i of idx)for(const j of idx)A[i][j]+=BigInt(z[x]*w[y]);
}return det(A);}
const one2=[1,1],one3=[1,1,1],z2=[3,1],z3=[4,1,1];
const D2=gram(2,one2,one2),J2=gram(2,z2,z2),M2=gram(2,z2,one2);
if(J2*D2!==M2*M2)throw Error("square two factorization");
const D3=gram(3,one3,one3),J3=gram(3,z3,z3),M3=gram(3,z3,one3);
if(J3*D3*81n!==M3*M3*80n)throw Error("square three ratio");

~~~
