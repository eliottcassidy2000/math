# Tame triangular Markoff–Hurwitz singularities are Morse points with one common lift clock

Extension of [Abdón et al., §3.1](https://arxiv.org/html/2612.27711v1#S3.SS1) and the [marked-unit lift comparison](https://github.com/eliottcassidy2000/math/blob/ea42f9a199ffae8cda0e0a9ba50e8fe57d4cc58a/research/markoff-hurwitz-star-equivalence-integral-lift-thickness.md). This is a theorem for ordinary p-adic polynomials, not a proof of an absolute shtuka or a global Diophantine conjecture.

## Tame critical point theorem
Let p be odd, E the square exponent matrix with columns e_i, and F=a+sum a_i x^{e_i}-b x^w with all coefficients units in Z_p, det E a unit. Put lambda=E^{-1}w and sigma=sum lambda_i, P=x^w. On the torus the log gradient is E(a_i T_i)_i-bPw. At a singular zero mod p, a_i T_i=lambda_i bP and a=(1-sigma)bP. Hence every lambda_i and 1-sigma is a unit. The logarithmic Hessian there is

H=bP E (diag(lambda)-lambda lambda^t) E^t.

The determinant lemma gives det H=(bP)^n(det E)^2 product(lambda_i)(1-sigma). In particular every torus singular zero is an ordinary quadratic singularity. For the fully triangular support and w=1 as in the paper, every boundary zero is smooth: if the first zero coordinate is j, j>=2 because a is a unit, and the derivative in coordinate j-1 receives exactly the nonzero last prefix term multiplied by its unit diagonal exponent. Higher terms and the mixed term vanish in that derivative.

Each singular residue x0 lifts to a unique p-adic critical point x*, by the invertible Hessian and multivariate Hensel. All these critical points have the same *critical value* c and the same quadratic discriminant class. Indeed their P agree modulo p by a=(1-sigma)bP. For two such critical lifts divide the equations a_i T_i=lambda_i bP; write z=P'/P in 1+pZ_p. The principal-unit parts of the coordinate ratios have logs u, satisfying E^t u = log(z)1. Consequently log(z)=w^t u=sigma log(z), hence z=1. (The Teichmuller parts of the ratios are killed in the principal-unit projection.) Therefore c=a-(1-sigma)bP is common. The determinant formula, and the square Jacobian change from log coordinates to ordinary coordinates, show the discriminant class of H/2 is common too.

The singular residue set is a single fiber of the marked torus map with exponent columns E and w, prescribed T_i=lambda_i a/(a_i(1-sigma)), P=a/(b(1-sigma)); it is either empty or a coset of its exponent kernel. Thus its size is exactly the kernel size from Smith data modulo p-1. This is a separate clock from the common critical height v_p(c).

## Exact lift recursion
In the ball x*+pZ_p^n the odd-prime analytic Morse reduction is F=c+Q(y) with Q unimodular quadratic and y in pZ_p^n. One proof: diagonalize the Hessian over Z_p; solve the first partial derivative for the first variable as an analytic function of the others on the ball, shift by that function, and factor the remaining first-variable square times a unit whose ratio to its value at the center lies in 1+pZ_p. Take its convergent square root, then induct on the remaining variables (Schur complement is unimodular). All changes and inverses preserve reductions on the ball.

Let A_m(t)=#{z mod p^m:Q(z)=t mod p^m}; A_0=1. For m>=2,
A_m(t)=[A_1(t mod p)-1_{p|t}] p^((n-1)(m-1)) + 1_{p^2|t} p^n A_{m-2}(t/p^2).
The first term counts every nonzero solution mod p by smooth lifting. The second substitutes z=pz', leaving p^n free final digits. Thus a singular residue contributes 1 at depth 1, and at depth k>=2 contributes 0 if p^2 does not divide c, otherwise p^n A_{k-2}(-c/p^2). A smooth residue contributes p^((n-1)(k-1)). Every singular residue has the same count because the finite classification of unimodular quadratic forms at odd p is by rank and determinant square class (or lift the mod-p isometry one digit at a time). No independence assumption on singular residues is needed.

## Checked sharp illustration: same residue, different quadratic clock
F_L=x^2+2xy^2+1+p^L-4xy. E=[[2,1],[0,2]], lambda=(1/4,1/2), sigma=3/4. The critical lift in the ball (1,1) is (1,1), c=p^L, cotangent Hessian determinant 8, quadratic determinant 2. At p=3 the quadratic is split since -2 is a square; at p=5 it is anisotropic. In the anisotropic case every nonzero quadratic value has even valuation, hence odd critical height L means the entire singular fiber dies at L+1. In the split case Q is equivalent to a unit times uv; the same height does not prevent integral points for L>=2.

Literal modular enumeration of (x,y) congruent to (1,1), in order of k from 1:
- p=3,L=3: 1,9,45,108
- p=3,L=4: 1,9,45,189,486
- p=5,L=3: 1,25,25,0
- p=5,L=4: 1,25,25,625,3750.
Replay: for k=1..min(5,L+1), M=p^k; loop x,y=1,1+p,...<M; count (x*x+2*x*y*y+1+p^L-4*x*y) % M == 0. No wild-prime assertion: if p divides det E the Hessian argument need not apply.

## Archive transfers
- [Frobenius precision quantization](https://github.com/eliottcassidy2000/math/commit/629f5a7b521fea6a3e82546d2f7d60a1e14a4fa7): keep the critical height as a marked valuation, rather than replacing it with residue data.
- [Quadratic Hensel layers](https://github.com/eliottcassidy2000/math/commit/2e76d25407f0fa09b17161cb950df72b50699b33): the quadratic recurrence distinguishes odd tame primes from the genuinely different dyadic case.
- [Fibonacci boxes and K4 perfect matchings](https://github.com/eliottcassidy2000/math/commit/c348170fd7158ae032f137b281c82f9bdb1277ac): a two-coordinate quadratic can split into two line factors, or retain an anisotropic norm; this is a marked quadratic read, not an identification of the Pythagorean tree with the singularity graph.

For an arithmetic tensor dictionary the local object is therefore not only the field exponent kernel but the pair (critical height, quadratic isometry type), plus the smooth boundary count. The separate p-adic invariants must survive a proposed global gluing.
