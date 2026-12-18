# Signed prime packets can program finite zero patterns in Henriksson's Selberg model

Source: Adam Henriksson, [A counterexample to the generalized Riemann
hypothesis for the full Selberg class](https://hexagonmath.org/pdf/2612.03876v1),
especially §§2–5. This note gives a conditional extension of the
construction and checks the relevant estimates with changed input.
It is not an independent Lean audit, nor a result about GRH for
Dirichlet, Dedekind, or automorphic L-functions.

## Constants and what they do

* 25 is both the radial Fourier dimension and the degree of the single
  gamma factor Γ(25s/2). The local denominator is
  P_t(X)=1-tX+tX^24-X^25=(1-tX)-X^24(X-t). Its unit-circle-root argument
  works for any integer degree d>=2 by replacing 24 and 25 by d-1,d;
  that fact alone says nothing about the global zero line.
* 16 controls the prime scale N^16; 9 controls the number N^9 of
  negative primes. The model factor 1-N^(9-16s) has the balance line
  9/16 and spacing 2π/(16 log N). Change either mark and the zero
  model changes. The rectangle has vertical sides 11/20 and 23/40,
  at 9/16 plus or minus 1/80. The norm line 3/5 is strictly to the
  right of all three. Therefore the absolute Dirichlet series has
  not been summed on the main-model zero line.
* The accidental square identity 9+16=25 is genuine arithmetic, not
  used as a Pythagorean hypothesis. In the proof 2*16>25 forbids
  two packet primes below the cutoff N^25; 9< (3/5)*16 makes the
  prescribed part small in the correction norm. With the 4/5 window,
  prime packets have room because 9<(4/5)*16. Rouché controls complex
  cancellation; it does not follow from unit modulus at the primes.
* Constants 64/5, 5/2, 1/64, and 1/80 refer to,
  respectively, the window exponent, the truncation error exponent,
  the correction norm target, and the distance to either side of the
  zero-control box. The rational parameters are not arithmetic
  identifications with their appearances in other projects.
* The other operative 11 is (25−3)/2: a first coordinate U of the
  uniform sphere in R^25 has density proportional to (1−u²)^11.
  It vanishes to order 11 at each endpoint, giving the 12 integrations
  by parts in the correction kernel (the last integration includes its
  boundary terms). Its even moments are (1/2)_k/(25/2)_k. In particular
  E U²=1/25 and E U⁴=3/(25·27)=1/225, from beta integration.
  This is a real 2–3–11 calculation in the proof's geometry, but not
  the independent square-sum doubling escape criterion.
* In the repo's [odd-square/prime doubling decoder](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/decoder_prime_square_20260925.md),
  11–25–24 occurs in every Hamiltonian path of Q_25 and {2,3,11}
  is the exact prime-doubling escape set. Those are independent
  finite/integer mechanisms. The [square-sum Pythagorean classification](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ap_square_pythagorean_20261019.md)
  illustrates where a Pythagorean identity really *does* constrain edges.
* The [aliquot carrier](https://github.com/eliottcassidy2000/math/blob/main/04-computation/vieta_perfect_aliquot_carriers_s644.py)
  normalizes triangular numbers by 8A+1=(2n-1)^2. Another exact check
  using the named primes: s(12p)=16p+28 for prime p>=5. Thus
  132=2^2*3*11 maps to 204=12*17, then to 300=12*25.
  The same formula cannot be reused at 25, because the cofactor
  is no longer prime. This is an independent occurrence of 16 and 25
  and a useful warning about changing admissible strata.
* The old [tournament L-function](https://github.com/eliottcassidy2000/math/blob/main/04-computation/tournament_L_function.py)
  explicitly withdraws its GRH interpretation: a finite reciprocal
  product has poles, not the desired zeros. Henriksson's packet
  mechanism is a true additive numerator cancellation after a
  global Fourier repair. A tournament reused as a sign bank needs
  that extra analytic construction; controlling local eigenvalue
  magnitudes is insufficient.

## Several signed packets and a preserved error budget

Fix finitely many distinct rational b_i in [16,19] and real coefficients
c_i. Let σ*=9/16. At scale N^b_i take floor(|c_i| N^(σ*b_i)) distinct
primes in the first interval of length N^(4b_i/5), with common sign
t_i=-sgn(c_i), omitting zero coefficients. Use Henriksson's P_t.
The prime lower count (1) provides all these primes; the windows are
disjoint for fixed distinct exponents and large N. The prescribed vector
norm at 3/5 is O(N^-3/5), so the same contraction hypotheses apply.
For real c_i of arbitrary fixed magnitude all implied constants may
depend on the packet list; the O(N^-3/5) still tends to zero.

Every product of two packet primes is above N^25, and P_0 has only
powers of 25 in its inverse. Consequently the exact support below
N^25 is still the disjoint classes k^25 and p k^25 (p a packet prime),
with coefficients 1 and t_i respectively. In §§4–5 the repaired
output above N^25 is estimated using only the bounded norm of z;
Lemma 5.1 thus keeps its O(N^-5/2) bound. In Proposition 5.2 the
additional checks per packet are:

1. The reflected integral contributes at most a constant times
   N^{50(1-2σ)+(σ*-(1-σ))b_i}. The exponent is maximal on the box at
   σ=11/20 and b_i=19, where it equals -229/80 < -5/2.
2. Extending the packet's k^25 sum has exponent
   σ*b_i + (25-b_i)/25 -25σ, again maximized at the same corner,
   where it equals -1129/400 < -5/2.
3. Replacing varying p by N^b_i costs O(N^{(σ*-σ-1/5)b_i}), uniformly
   on the box. This is O(N^-3) since σ*-σ<=1/80 and b_i>=16.
   The floor cost is O(N^-b_iσ).

As a result, conditional on the preprint's correction operator and
verification of its Selberg axioms, the same class of degree-25 outputs
has the approximation
```
F_N(s) = ζ(25s) [1 - Σ_i c_i exp(-b_i w)] + O(N^(-5/2)),
w=(s-9/16) log N,
```
uniformly on the original box. Arithmetic visibility is on the
w-scale; a sign-only tournament remains a proposed choice of packets,
not a global automorphic object.

## Two consequences of retaining the scale marks

**Arbitrary finite distinct real offsets.** For r fixed and real
u_1<...<u_r choose r distinct rational exponent marks and solve
Σ c_i exp(-b_i u_j)=1. The system is nonsingular: nontrivial linear
combinations of r distinct real exponentials have at most r-1 real
zeros counted with multiplicity (divide by one exponential, apply
Rolle, and induct). Including the constant shows the model has r
simple roots at the u_j. By the rational b_i, all these roots repeat
at w=u_j+iL, with L a common positive imaginary period. Each has one
corresponding simple F_N zero within O(N^-5/2 / log N) of
9/16+(u_j+iL)/log N by Rouché; use the conjugate row as well.
This programs separate real displacements in the same
off-critical cluster, not a GRH claim about conventional arithmetic families.

**Coalescing model roots.** Instead choose c_i to be the Lagrange
weights for evaluation at b=0 on the r exponent marks. Then
Σ_i c_i=1 and Σ_i c_i b_i^k=0 for 1<=k<r while the r-th moment
does not vanish (the error for b^r is the nonzero product of all b_i).
The model has an exact r-fold zero, and the same Rouché argument gives
a cluster of r actual zeros counted with multiplicities within
O_r(N^(-5/(2r))/log N) of each fixed repeat. This does not assert
that the zeros themselves coalesce exactly.
