# Exact scalar square-zero product defects through six axes in characteristic two

2026-12-23. Extends the nilpotent deformation method of crypto-notes 000211 and Shannon's exact matrix-product residual model (212fb6437b4223be7e6c7becb383dc3ba6a1334a). The scalar residual XY in the d-axis square-zero ring is now classified through d=6, with a general recursive normal form for every d. The 16- and 64-monomial algebras retain exactly the mixed higher-degree obstruction rather than only its first-jet shadow.

Let q be a power of 2, R=F_q[e_1,...,e_d]/(e_1²,...,e_d²), and m its maximal ideal. For X,Y independently uniform in m, multiplication by X on m is a linear map of rank r(X), so
  Pr[XY=0] = q^(-(2^d−1)) sum_(X in m) q^(-r(X)).
Write mu_X for multiplication on the WHOLE ring. In characteristic two every element of m squares to zero, so mu_X²=0. For X≠0, rank(mu_X|m)=rank(mu_X)−1: the constant input contributes X, which cannot be in the product Xm since that would say X(1−z)=0 for a nilpotent z, with 1−z a unit. Write H_X=ker(mu_X)/im(mu_X), so rank(mu_X)=(2^d−dim H_X)/2.

## 1. Recursive quadratic normal form, all d

If X has nonzero linear part, a change of variables sends X to e_1. Indeed any assignment of generators to maximal-ideal elements with invertible linear parts is an algebra automorphism: each new generator squares to zero, and the finite nilpotent filtration proves invertibility. Then rank(mu_X)=2^(d−1) and r(X)=2^(d−1)−1.

Otherwise put the quadratic leading part in alternating normal form of rank 2r, using a linear change of variables. One can remove all higher terms touching a nondegenerate pair. For the first pair write
  X=e_1 e_2 A + e_1 B + e_2 C + D,
where A,B,C,D depend only on the other generators, A is a unit of constant term 1 and B,C have degrees >=2 (quadratic cross terms already cleared). Complete the pair:
  X=[A(e_1+A^(-1)C)] [e_2+A^(-1)B] + D−A^(-1)BC.
Both bracketed elements are new generators with the original linear parts, so this is a genuine change of marked coordinates. The residual uses only the other generators; its quadratic part is unchanged since BC has degree >=4. Iterate through the r pairs. Hence X is equivalent to
  e_1e_2+...+e_(2r−1)e_(2r)+Z,
where Z belongs to degree>=3 in the radical algebra on d−2r variables. For uniform higher coefficients at a fixed quadratic leading part, Z is uniform in its higher-degree radical space. At each step the coefficients D are translated by an expression independent of D, and the remaining radical coordinates are unchanged.

Multiplication by e_1e_2 on the four-dimensional pair algebra has one rank-one map and two homology dimensions. Since multiplication by X is the sum of square-zero differentials in the tensor factors (char2), the tensor-product homology has dimension
  dim H_X = 2^r dim H_Z.
This follows by choosing bases of the contractible pairs and homology in each factor (ordinary finite-dimensional Kunneth). It gives the exact recursive rank formula as soon as the higher-degree radical multiplication is characterized, retaining the actual radical rank rather than independent first-jet counts.

## 2. Four and five axes

Use A_(n,r) for the number of alternating forms of rank 2r on n coordinates:
  A_(n,r) = GaussianBinomial(n,2r)_q * q^(r(r−1)) * product_(i=1)^r (q^(2i−1)−1).
This counts the support subspace and a nondegenerate alternating form on it (equivalently GL/Sp count).

At d=4, the exact rank/count table for multiplication on m is:
|stratum|rank|number of X|
|---|---:|---:|
|nonzero linear|7|(q^4−1)q^11|
|quadratic rank2|3|A_(4,1)q^5|
|quadratic rank4|5|A_(4,2)q^5|
|zero quadratic, nonzero cubic|1|(q^4−1)q|
|top or zero|0|q|
Explanation of cubic stratum: every nonzero 3-form on four coordinates is decomposable by duality, and multiplication maps just the complementary first-jet direction onto degree4. The top perturbation changes no multiplication on m.

At d=5:
|stratum|rank|number of X|
|---|---:|---:|
|nonzero linear|15|(q^5−1)q^26|
|quadratic rank4|11|A_(5,2)q^16|
|quadratic rank2, radical cubic zero|7|A_(5,1)q^15|
|quadratic rank2, radical cubic nonzero|9|A_(5,1)(q−1)q^15|
|cubic dual alternating rank2|3|A_(5,1)q^6|
|cubic dual alternating rank4|5|A_(5,2)q^6|
|nonzero quartic, no lower terms|1|(q^5−1)q|
|top or zero|0|q|
Here a nonzero cubic C gives a degree-one→degree-four map dual to an alternating 2-form, of rank 2r. Its degree-two→top map is onto, so higher coefficients in the latter row add no rank. Quadratic strata follow from the pair normal form with radical dimension1 or3. At radical dimension3 the only higher coefficient is top degree, hence H_Z=8 or6.

At q=2 these tables give
  d=4: Pr[XY=0]=425/32768,
  d=5: Pr[XY=0]=143873/2147483648.
The d=4 full multiplication census over all 32768 X independently returned ranks {0:2,1:30,3:1120,5:896,7:30720}. The d=5 representatives were checked directly by bitwise elimination. The formulas reproduce the prior d=2,3 values 5/8 and 23/128.

## 3. Six axes: the exact remaining mixed quotient

The ring has 64 monomials and dim m=63. Linear and quadratic strata follow the recursion. For quadratic rank2 (r=1), radical dimension4. Its higher part Z is zero, pure nonzero top, or nonzero cubic with any top term; dim H_Z=16,14,12 respectively. The full X ranks on m are 15,17,19. For quadratic ranks4 and6 the radical dimensions2 or0 have no higher terms, giving ranks23 and27.

It remains to classify X with zero linear and quadratic parts. Let C be its leading cubic and U its quartic. For C≠0, write A: degree1→degree4 for multiplication by C, and let K=ker A have dimension h. Multiplication by C from degree2→degree5 is the dual of A under perfect complementary-degree top pairings; its rank is 6−h. The degree3→degree6 map is onto. Mod out that already-present top direction. The remaining multiplication map from degrees1,2 to degrees4,5 has block triangular form
  [[A,0],[B,A^*]],
where B is multiplication by U. Thus
  r(X)=2(6−h)+1+rank(B|K projected to coker A^*).
The cokernel is canonically dual to K under the top pairing, so the final correction is exactly the alternating form
  (v,w) -> [top coefficient of U v w]  on K.
Every alternating form on K is obtainable by restriction, because a quartic U is dual to an alternating 2-form on six coordinates. With uniform quartic coefficients the residual form on K is uniform. This is the mixed shore quotient absent from the lower proper jets; signs and named kernel directions are essential.

What can h be? If v*C=0, choose v as first generator: the coefficient of v times every cubic term not involving v forces that term zero, so C is divisible by v. For independent v's, divisibility by all implies divisibility by their product. Hence a nonzero cubic has h<=3. If h>=2, divisibility by two gives C as their product times a nonzero third independent linear factor, so h=3. The cases are exactly h=0,1,3:
- h=3: decomposable cubics, count D_3=GaussianBinomial(6,3)_q (q−1).
- h=1: choose the unique line of common factor, then a rank4 alternating 2-form in the 5-dimensional quotient (rank2 would be decomposable and give h=3); count D_1=GaussianBinomial(6,1)_q A_(5,2).
- h=0: remaining D_0=q^20−1−D_1−D_3.
For h=0,1 the residual alternating form has rank zero automatically. For h=3 it is uniform over the q³ alternating forms: rank0 in one case and rank2 otherwise.

If C=0 but U≠0, the degree1→degree5 matrix is alternating of rank 2r (U dual to a 2-form), and degree2→degree6 is onto. Thus rank on m is 2r+1, independent of higher terms. If U=0 but quintic leading term nonzero, rank is one; pure top or zero rank zero.

## 4. Complete six-axis count table

|X stratum|rank on m|number|
|---|---:|---:|
|nonzero linear|31|(q^6−1)q^57|
|quadratic rank6|27|A_(6,3)q^42|
|quadratic rank4|23|A_(6,2)q^42|
|quadratic rank2, radical cubic nonzero|19|A_(6,1)(q^4−1)q*q^37|
|quadratic rank2, radical pure top nonzero|17|A_(6,1)(q−1)q^37|
|quadratic rank2, radical zero|15|A_(6,1)q^37|
|cubic h=3, residual rank0|7|D_3 q^19|
|cubic h=3, residual rank2|9|D_3(q³−1)q^19|
|cubic h=1|11|D_1 q^22|
|cubic h=0|13|D_0 q^22|
|quartic dual rank2|3|A_(6,1)q^7|
|quartic dual rank4|5|A_(6,2)q^7|
|quartic dual rank6|7|A_(6,3)q^7|
|quintic nonzero|1|(q^6−1)q|
|top/zero|0|q|

All counts sum to q^63. At q=2, A_(6,1),A_(6,2),A_(6,3)=651,18228,13888 and D_3,D_1,D_0=1395,54684,992496. Therefore the exact scalar zero-product probability is
  **Pr[XY=0] = 23408410625 / 9223372036854775808**.
Independent Gray-code census of all 1,048,575 nonzero cubic coefficient masks reproduced the three h counts. Exact integer additions of every table row gave total 2^63.

## Replay notes

For independent checking of cubic kernels at q=2:
```js
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
let c3=[],c4=[];for(let i=0;i<64;i++){let k=pop(i);if(k===3)c3.push(i);if(k===4)c4.push(i)}
let ids=new Map(c4.map((x,i)=>[x,i])),row=Array(6).fill(0),hist={},prev=0;
for(let n=1;n<1<<20;n++){
 let gray=n^(n>>1),bit=31-Math.clz32(gray^prev);prev=gray;let m=c3[bit];
 for(let j=0;j<6;j++)if(!(m&(1<<j)))row[j]^=1<<ids.get(m|(1<<j));
 let basis=Array(15).fill(0),r=0;
 for(let v of row)while(v){let j=31-Math.clz32(v);if(basis[j])v^=basis[j];else{basis[j]=v;r++;break}}
 let h=6-r;hist[h]=(hist[h]||0)+1;
}
console.log(hist); // {0:992496,1:54684,3:1395}
```

The prior 64-context/6-probe tournament archive, the distinct-prime versus repeated-prime Ferrers square/hexagon, and the golden mixed quotient missed by two lattice reductions now meet concretely: six axes give a 64-monomial ring, and its first visible correction beyond a cubic defect is an alternating form on a named kernel, of rank either zero or two in the only nontrivial radical case. It is not enough to know the dimension of that kernel; retaining the restricted alternating form distinguishes the two actual probabilities. This is a finite characteristic-two deformation model, not a proof of absolute shtuka existence.
