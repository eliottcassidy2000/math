# Two residue views of Aut of a mixed-exponent abelian group and their hidden commutator

2026-12-21. This builds on Gauss's intrinsic exponent flag and Lagrange's Ferrers normalizer. It identifies a precise obstruction to recognizing one reduction kernel from the abstract automorphism group, and an exact joint replacement. No ordinary-Aut halting compiler is claimed.

Let A=⊕_{i=1}^h (Z/p^{e_i})^{d_i}, e_1<...<e_h, H=Aut(A). Use two natural representations: H on A/pA (top), and on A[p] (socle, coordinates p^{e_i−1} times generator). Let K_t,K_s be the respective kernels.

## The two kernels cannot individually be characteristic

Use the perfect symmetric pairing A×A→Q/Z given by Σ_{i,j} x_{ij}y_{ij}/p^{e_i} mod Z. If g* is its adjoint, g↦(g*)^−1 is an automorphism of H. The induced perfect pairing of A/pA with A[p] intertwines the two representations. Therefore inverse adjoint interchanges K_t and K_s. If h≥2, choose one coordinate of exponent a<b: the shear L from short to long, with long coordinate increased by p^{b−a} times short coordinate, belongs to K_t but not K_s. (It sends the short p-torsion generator to itself plus the long p-torsion generator.) Its transpose-direction shear lies in K_s but not K_t. Consequently neither single kernel is characteristic in H. The unlabeled abstract H cannot distinguish them equivariantly. For a homogeneous group the two coincide. The unordered pair is preserved by this duality, but no assertion that it is preserved by *every* abstract automorphism is made.

## Exact joint quotient: two triangular tilings sharing their diagonal

Write D=∏ GL_{d_i}(F_p), and let P_+,P_- be the opposite block triangular parabolics in GL_r(F_p) with diagonal map to D, where r=Σ d_i. The map H→P_+×_D P_- from the two representations is surjective. Indeed an endomorphism block from exponent e_j to e_i is divisible by p^{max(0,e_i−e_j)} in its target. For i<j it contributes an arbitrary mod-p top block and zero socle block; for i>j it contributes an arbitrary socle block after removing the mandatory p^{e_i−e_j}, and zero top block. The diagonal blocks contribute the same residue to both. Choose integral lifts independently. The endomorphism is invertible because its top map is invertible: A=im(g)+pA, then iteration gives A=im(g)+p^{e_h}A=im(g). Finite surjectivity gives an automorphism.

Thus
H/(K_t∩K_s) ≅ P_+×_D P_-.
Let s=Σ_{i<j} d_i d_j. Each one-shore quotient has order |D|p^s; the joint quotient has |D|p^{2s}. Its normal unipotent part is the product of the two opposite unipotent radicals, with their *independent* multiplication, and the diagonal acts on both. The missing factor between the single and joint report is exactly p^s. For a Ferrers normalizer partition (1,1,m,k), s=1+2m+2k+mk=2r−3+mk. For all d_i=1 this is exactly a pair of triangular arrays with one common diagonal: r(r−1) off-diagonal degrees of freedom, not just one triangle. It is not multiplication in GL_r(F_p) across both shores. The gap below explains why.

## Mixed commutator retains an exponent, and the dyadic adjacent case loses one bit

Restrict to A_0=C_(p^a)⊕C_(p^b), a<b, d=b−a, t=p^d. Write U=[[1,1],[0,1]], L=[[1,0],[t,1]], entries read in the row's modulus. U belongs to K_s and L to K_t. Their images in the joint quotient commute (indeed one is entirely upper and the other entirely lower). Yet in H the commutator C=ULU^−1L^−1 is
[[1+t+t²,−t],[t²,1−t]].
It lies in the common kernel, not identity. In particular the long diagonal entry is 1−p^(b−a), marking the exponent gap exactly in the coordinate chart.

For p odd or d≥2, C has order p^a. Let J=C−I. Every numerical entry is divisible by p^d, and the bottom-right has valuation exactly d. Expand C^(p^u) by the binomial theorem. For j≥2 the coefficient Bin(p^u,j) has valuation at least u−v_p(j), and d(j−1)−v_p(j)≥1 in these cases. All terms past the linear term therefore have entries divisible by p^(d+u+1). At u=a−1 the long diagonal entry of C^(p^u)−I has valuation b−1, nonzero; at u=a all matrix entries vanish in their moduli. This includes a=1, where the lower witness uses u=0.

For p=2,d=1 the exact answer is 2^max(1,a−1). Here C=[[7,−2],[4,−1]], and
C²−I=[[40,−12],[24,−8]].
Top row has minimum valuation2, attained at the second entry; bottom row has minimum valuation3. For (C²)^(2^u)−I the leading term preserves these respective minima u+2 and u+3: j-fold matrix products have minimum valuation at least 2j in the top row and 2j+1 in the bottom row, and v2 Bin(2^u,j)≥u−v2(j); the higher terms gain at least one extra bit. Thus C² has order 2^max(0,a−2), and C itself is nontrivial even at a=1. The adjacent dyadic gap drops one order bit after a≥2; the other prime-power cases retain the entire smaller exponent in the mixed commutator.

This is a literal version of the old comparison-algebra principle: the two opposite reductions together erase a mixed product, but retaining the commutator reads a previously hidden p-adic direction. The ordinary group H does not erase it. Its intrinsic identification without a chart, followed by an ordinary Aut successor that uses it, is the next problem.

## Replay
For p=2,3,5 and all 1≤a<b≤8, the following finite check validates the predicted order (row reduction performed exactly with BigInt). 
```js
for(let p of [2n,3n,5n])for(let a=1;a<8;a++)for(let b=a+1;b<=8;b++){
 let A=p**BigInt(a),B=p**BigInt(b),t=p**BigInt(b-a);
 let red=(x,m)=>(x%m+m)%m;
 let mul=(x,y)=>[red(x[0]*y[0]+x[1]*y[2],A),red(x[0]*y[1]+x[1]*y[3],A),red(x[2]*y[0]+x[3]*y[2],B),red(x[2]*y[1]+x[3]*y[3],B)];
 let x=[red(1n+t+t*t,A),red(-t,A),red(t*t,B),red(1n-t,B)];
 let I=[1n,0n,0n,1n],u=0;
 while(x.some((v,i)=>v!==I[i])){
  let z=I;for(let j=0n;j<p;j++)z=mul(z,x);x=z;u++;if(u>20)throw Error("order");
 }
 let want=p===2n&&b===a+1?Math.max(1,a-1):a;
 if(u!==want)throw Error([p,a,b,u,want].join(","));
}
```

## Related structures
- [Gauss's intrinsic flag from p-primary exponents](https://github.com/eliottcassidy2000/math/blob/db2283e0634729215e13933baa5c1238ee1daa0c/research/gauss-ferrers-selector-characteristic-derived-core-of-normalizer.md) and [Lagrange's characteristic mask in the selected normalizer](https://github.com/eliottcassidy2000/math/blob/925d662dabc07e0c5bc11d4ce787c79e6c6fae54/research/lagrange-automorphism-tower-ferrers-mask-characteristic-in-normalizer.md). This answers the individual-kernel recognition question negatively and replaces the quotient without choosing a shore.
- [Recamán's exact landing gate](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/recaman_852655_landing_gates_20261201/README.md) shows why an isolated state without the marked visited register cannot determine its next step. The two reduction reports here genuinely forget a commutator, rather than merely coinciding numerically.
- [Joint move squares](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/chanpak_joint_move_squares_20261201/README.md) independently record the mixed corner beyond two marginal moves. The mixed commutator gives an exact p-adic cost for separating the two triangular shores of a matrix.
- [Ferrers counter selector](https://github.com/eliottcassidy2000/math/blob/main/research/shannon-automorphism-subgroup-ferrers-universal-counter-tower.md) and the archive's repeated comparison-lattice hidden-product principle. The common-kernel mixed element is an actual automorphism, not an artificial added extension.

Scope: duality obstruction, full two-view quotient, and exact mixed commutator order. Neither joint kernel characteristicity under all abstract automorphisms nor a pure ordinary-Aut transition has been proved.
