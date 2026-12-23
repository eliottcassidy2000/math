# Exact multiaxis Taylor defects for zero products of rectangular matrices

23 December 2026. Proof-method transfer from [crypto-notes 000211, partition rank versus analytic rank](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000211-partition-rank-vs-analytic-rank), in particular [its deformation defect and Taylor decomposition](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000211-partition-rank-vs-analytic-rank/tex/taylor.tex), [bounded-degree kernel evaluation](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000211-partition-rank-vs-analytic-rank/tex/solutions.tex), and the [geometric-halving argument](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000211-partition-rank-vs-analytic-rank/tex/family.tex). The source's defect measures how many higher-order choices disappear after subtracting Jacobian rank. Here the defect is computed exactly on a rectangular two-chart matrix product at every base rank pair. This is a finite same-field model for the missing mixed overlap direction, not a global shtuka.

## 1. Normal form over any finite local algebra

Let K=F_q. For a>=0,b>=0,c>=0 let A be a-by-b, B b-by-c, and suppose A_0 B_0=0 over K. Write r=rank A_0,s=rank B_0, t=b−r−s>=0, a'=a−r,c'=c−s. The ambient variable count is N=ab+bc and the Jacobian rank of the equation AB=0 at (A_0,B_0) is
```
sigma=rc+(a−r)s.
```
Let R be any finite commutative local K-algebra with residue K and maximal ideal m. The actual deformations of (A_0,B_0) over R satisfying AB=0 are in bijection with a free bank of
```
f=r(a+b−r)+s((b−r)+c−s)
```
coordinates in m and a residual pair
```
X in Mat_(a'×t)(m), Y in Mat_(t×c')(m), XY=0.
```
The bijection is a genuine sequence of invertible pivot operations, not just equality of dimensions. Choose ground bases so the A pivot has I_r as its first block and B has its surviving s-dimensional image in the kernel complement. Write A in blocks, use its unit r-by-r pivot P to eliminate the top off-diagonal block and use row elimination on the bottom block. Record P, the original top-right and bottom-left blocks as free parameters, and the residual A'=A22−A21 P^(-1) A12. Apply the inverse column transformation to B. The first r rows of transformed B must be zero, and the residual equation is A'B'=0. B' has an invertible s-by-s pivot at the base. Perform the same elimination with the roles of domain and range interchanged, recording its three free pivot blocks and transforming A' compatibly. The first s columns of the transformed A' are forced zero; the remaining equation is XY=0. Every pivot has the same fixed base value and is automatically invertible in a local algebra. Reversing the elimination gives a unique original pair. This also proves the Jacobian claim by setting m²=0 and counting the free linear variables: f+t(a'+c')=N−sigma.

For the source's square-zero algebra R_d=K[e_1,...,e_d]/(e_i²), dim m=2^d−1, the exact Taylor defect is therefore
```
delta_d(A_0,B_0)=-log_q Pr[X Y=0],
```
with independent uniform residual matrices in m. It depends only on the residual dimensions a',t,c'; the original rank pair is accounted for in the genuine smooth factor. This sharpens the source's abstract decomposition on this family: d=1 has no defect even at residual singularities, while d=2 detects every residual triple of positive dimensions.

## 2. Two named jets: exact rank census

Write X=e1 X1+e2 X2+e12 X12 and similarly Y. The only nontrivial equation is X1 Y2+X2 Y1=0; X12,Y12 are free. Concatenate X1,X2 into a' by 2t, and stack Y2,Y1 into 2t by c'. Thus
```
q^(-delta_2)=q^(-2a't) sum_j R_q(a',2t,j) q^(-j c'),
R_q(A,B,j)= product_(i=0)^(j−1)((q^A−q^i)(q^B−q^i)/(q^j−q^i)).
```
R_q is the usual exact rank count (factor full row/column spaces, divide by GL_j). The rank minors determine the complete two-leg defect. The summand exponent as q grows is minus [(a'−j)(2t−j)+j c']; the minimizing j gives the leading defect exponent, with multiplicity at tied minima. This is a local bilinear matrix multiplication tensor with an actual doubled middle space, not the unmarked sum of two scalar tests.

## 3. Three named jets: dependency on a coupled matrix kernel

Let X_i,Y_i be the first jets, i=1,2,3. The size-two equations are X_i Y_j+X_j Y_i=0 for i<j. Fix the three X_i matrices, let U=sum im X_i, u=dim U, and let k_X be the dimension of
```
K_X={ (y1,y2,y3) in (K^t)^3: X_i y_j+X_j y_i=0, i<j }.
```
The stacked first jets of Y have columns independently in K_X. Conditional on the size-two equations, their common row space W has dimension w with probability R_q(k_X,c',w)/q^(k_X c'). At the top jet the new condition is linear in the second jets. Its entire image is the matrix space
```
U⊗(K^c')* + K^a'⊗W
```
of dimension u c'+a' w−u w. This follows by varying the second-jet pair whose complementary singleton is each i, separately on either side. The intersection of the two spaces is precisely U⊗W. Thus the exact three-axis defect partition function is
```
q^(-delta_3)
= q^(-3t(a'+c')) sum_(X1,X2,X3) sum_(w=0)^min(k_X,c')
  R_q(k_X,c',w) q^(-u c'-(a'−u)w).
```
Highest jets are free. The outer sum only enumerates first X jets rather than all six jets or all Y values; the named coupled kernel dimension k_X cannot be inferred from the ranks of the individual X_i alone.

When residual t=1, the outer sum collapses to at most a'+1 rank classes and three support types. For u>=2 two of the Xi are independent, forcing all y_i=0, so k_X=0. For u=0, k_X=3. For u=1 choose their common line and write X_i=alpha_i v. In odd characteristic the three equations alpha_i y_j+alpha_j y_i=0 give k_X=1 when the support of alpha has size 1 or 2, and k_X=0 at support 3 (the final remaining coefficient is 2 times a unit). In characteristic two k_X=1 for every nonzero alpha. The number at support j is [(q^a'−1)/(q−1)] binom(3,j)(q−1)^j. Higher u classes use R_q(a',3,u). This gives a closed all-size t=1 three-jet formula with a real characteristic-two exception, not a number coincidence.

At a'=t=c'=1 the exact two-/three-axis probabilities are:
- q=2: 40/64 and 2944/16384;
- q=3: 297/729 and 199017/4782969.
These were independently enumerated by multiplying the actual square-zero polynomials, and agree with the rank expressions. In the three-axis probability the highest X,Y coefficients contribute q² free choices.

## 4. General final-layer obstruction: one mixed direction that proper faces miss

For d>=3, fix every X_S,Y_S with 1<=|S|<=d−2 satisfying all coefficient equations of size <=d−1. Such equations do not involve the d−1 or d jets. At the top equation the new (d−1)-jets again span exactly U⊗(K^c')*+K^a'⊗W, with U,W the spans of the first jets. The already determined offset is
```
C_d=sum_(S disjoint T, S union T=[d], |S|,|T|>=2) X_S Y_T.
```
So extension is possible IF AND ONLY IF its image in
```
(K^a'/U) ⊗ ((K^c')*/W)
```
is zero. If it vanishes there are exactly q^[d t(a'+c')−u c'−(a'−u)w] choices of the (d−1)-jets, and all d-jets remain free. Otherwise there are none. This is an exact final-layer arithmetic budget on every fixed prior chart, not an average and not a determinant alone.

For d=4 and positive residual dimensions take X_12=E and Y_34=F with EF!=0, all remaining lower jets zero. Every nonempty proper face of the four-axis cube is flat (all of its coefficient equations vanish). The first jets have U=W=0, yet the joint top equation has nonzero offset EF. No third- or fourth-degree adjustment can repair it. In the scalar case E=F=1 this is one literal missing mixed bit. It is valid in every characteristic. More generally two disjoint nonempty higher-order supports give the first obstruction exactly at their union. This is the concrete distinction between reading each local reduction and carrying the actual joint overlap.

## 5. Reproduction and archive

```js
function scalar(q,d){
 let K=1<<d,lim=q**(K-1),rows=[];
 for(let n=0;n<lim;n++){let x=new Int8Array(K),v=n;for(let i=1;i<K;i++){x[i]=v%q;v=Math.floor(v/q)}rows.push(x)}
 let count=0;
 for(let x of rows)for(let y of rows){let ok=true;for(let S=1;S<K&&ok;S++){let v=0;for(let i=(S-1)&S;i;i=(i-1)&S)v+=x[i]*y[S^i];if(v%q)ok=false}if(ok)count++}
 return [q,d,count,lim*lim]
}
for(let q of [2,3])for(let d of [2,3])console.log(scalar(q,d));
```
The d=3 formula was separately evaluated for a',c'=1,2 and q=2,3,5 using the rank count. This is an exact finite jet obstruction, not a numerical analogy.

Three fresh archive draws: [Erdős 600 affine offset active-rank bank](https://github.com/eliottcassidy2000/math/blob/fd1172f6d4c123ae8741320ae383393f876690b6/research/erdos600_hall_affine_two_exterior_transport_decoder_20261214.md) keeps an offset after eliminating a forest potential; [two marked BSD Frobenius lanes](https://github.com/eliottcassidy2000/math/blob/c26614f4ba5a5d728242319c49aa59cd7f9a3243/research/shannon-bsd-nonabelian-frobenius-lanes-symmetric-two-lane-rationality.md) keeps actual coordinate representation instead of just abstract generating labels; [cubic pinch matching Gram/holonomy](https://github.com/eliottcassidy2000/math/blob/5887c526c08053d67ea3e4106e0250067a8da9db/research/shannon-erdos151-cubic-pinch-matching-twist-gram-petersen-cube.md) separates pair overlaps from the joint mixed closure. All three use the same preservation distinction sharpened here by the coker tensor. None is a deduction of the corresponding open conjecture.

I read note 211's mathematical original TeX sections (introduction, matrix peeling, general Taylor defect, multilinear facts, bounded-degree solution grid lemma, entropy halving, field-extension constants and consequences). Lean execution and external dependency reproduction remain separate. The new explicit model computes a defect in the source's sense; its top obstruction is a useful local test for absolute-shtuka chart gluing, not a global effectivity proof.
