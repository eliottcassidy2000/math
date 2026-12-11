# A low-degree deck read can be much cheaper than every quotient norm

[Riemann's repunit threshold](https://github.com/eliottcassidy2000/math/commit/dcfd8fe21fe59ff7f93cd0148b5a6400ce258) and [the rank-R norm selector](https://github.com/eliottcassidy2000/math/commit/f5030e47d7301ef796579d305d13e0c81018ab6f) give sharp guarantees when only the number of marks is known. For a specified projective mark set, the least degree of a quotient norm and the least degree of an arbitrary homogeneous selector are different invariants.

Fix F_q and a nonempty subset S of projective directions in a vector space V of dimension R. Define a quotient norm to be a polynomial Norm from F_(q^e) to F_q of L(v), with L:V→F_(q^e) F_q-linear. It is nonzero exactly when L(v) is nonzero. Thus its smallest allowable degree is R minus the largest dimension of a subspace whose nonzero directions miss S. By contrast any homogeneous polynomial nonzero on S is sufficient for the local coefficient-CRT step.

## Exact deterministic separations

For even R=2h over F₂ use P=Σ x_i y_i and let S be the complement of its projective zero locus. The polar form of P is nondegenerate alternating, so every subspace on which P vanishes is isotropic and has dimension at most h. The subspace y=0 attains h. Consequently a quotient norm needs degree h while P has degree two. If h≥2 no linear form works, since its zero hyperplane would have dimension 2h−1. The same proof applies to this split quadratic form in any characteristic (the polar form is nondegenerate and its orthogonal-complement law gives the dimension bound).

A small example at rank four over F₂ is x₁x₂+x₃²+x₃x₄+x₄². Its projective zero set has five points and contains no line; the other ten points are selected by this quadratic, and need degree three with quotient norms. The exact replay below checks that example and the first three split cases.

## Fixed-degree selectors with norm degree almost R

For each fixed d≥3 and each finite q, there exist degree-d homogeneous polynomials P whose nonzero mark set forces quotient norm degree

    R − O_d(R^(1/(d−1))).

The underlying zero-subspace scale is sharp up to constants: *every* degree-d homogeneous polynomial has a zero subspace of dimension Ω_d(R^(1/(d−1))). Here a zero subspace only needs to be zero as a function on its F_q points; the lower-bound construction actually makes the restricted polynomial identically zero.

**Small zero-space construction.** Draw P uniformly from the vector space of degree-d forms. For a fixed k-dimensional subspace U, restriction is surjective onto the homogeneous forms on U. Its evaluation rank on U(F_q) is at least binom(k,d): the squarefree monomials of degree d are linearly independent as functions, even for q=2. This follows by induction in the coordinates because their partial degrees are less than q. Thus the probability that P vanishes at every point of U is at most q^(-binom(k,d)). The number of k-spaces is at most q^(k(R−k)+k), by counting independent ordered bases. If binom(k,d)>k(R−k)+k, a union bound gives some P with no such k-space. For any fixed positive δ, taking k nearest above (1+δ)(d!R)^(1/(d−1)) suffices for large R. The result is a finite-field existence argument, not a claim about typical integer height.

**Every form has a substantial zero subspace.** Start with W=0. Given an algebraic zero subspace W of dimension k, take v in a fixed complement and expand P(Σ y_j w_j + tv), with w_j a basis. The coefficient of t^i y^α, |α|=d−i, is homogeneous of degree i in v. To make W+F_qv an algebraic zero subspace, impose these vanishing equations for 1≤i≤d. Their degree sum is at most

    Σ_(i=1)^d i binom(k+d−i−1,d−i) = binom(k+d,d−1).

At k=0 only the equation P(v)=0 is used, with the same degree sum. The identity comes from the coefficient of z^(d−1) in (1−z)^(-k−2). If R−k exceeds that degree sum there is a nonzero solution in the complement: sum the product of (1−F_i^(q−1)) over the complement. Every monomial has some variable exponent below q−1, so the sum is zero in the residue field. Therefore the number of solutions is divisible by the characteristic and cannot be one; the zero vector is already a solution. Iteration gives the stated Ω_d scale, e.g. any dimension less than (1−δ)((d−1)!R)^(1/(d−1)) for large R. Neither half of the proof assumes q>d.

## Consequence and scope

In a simultaneous integral descent where actual marked sets can be inspected, a homogeneous local polynomial certificate should be retained when it is cheaper than a quotient norm. The coarse projective-repunit bound remains sharp for adversarial sets of a given cardinality. Conversely, for norm forms alone the *zero subspace* is the additional constraint; replacing its absence by the absence of arbitrary polynomial zeros would unnecessarily inflate degree, even though both pass the same local unit test. This changes the coefficient-CRT degree and dimension, not the CRT modulus in the height.

One must still align *homogeneous degrees* at different places. A quotient norm can always be constructed at every larger degree by embedding the same linear quotient into a larger extension; this flexibility is not automatic for a general nonvanishing form, although powers preserve nonvanishing at multiples of its degree. The separation above is already a local obstruction, or applies to families with a common low degree at the places in question. No assertion of simultaneous all-place shtuka descent is made.

## Exact replay

```js
const assert=require("node:assert/strict");
function exactZeroSubspaceRank(dim,Q){
 let S=new Set([0]);
 function walk(A){
   if(A.size>S.size)S=A;
   for(let u=1;u<(1<<dim);u++){
      if(A.has(u)||Q(u))continue;
      const B=[...A].map(x=>x^u);
      if(B.every(x=>Q(x)===0)) walk(new Set([...A,...B]));
   }
 }
 walk(S);return Math.log2(S.size);
}
const bit=(x,j)=> (x>>j)&1;
for(const d of [2,4,6]){
 const Q=x=>Array.from({length:d/2},(_,i)=>bit(x,2*i)*bit(x,2*i+1)).reduce((s,t)=>s^t,0);
 assert.equal(exactZeroSubspaceRank(d,Q),d/2);
}
const ell=x=>bit(x,0)*bit(x,1)^bit(x,2)^bit(x,2)*bit(x,3)^bit(x,3);
assert.equal(Array.from({length:16},(_,i)=>i).filter(x=>ell(x)===1).length,10);
assert.equal(exactZeroSubspaceRank(4,ell),1);
console.log("Four exact examples.");

```
