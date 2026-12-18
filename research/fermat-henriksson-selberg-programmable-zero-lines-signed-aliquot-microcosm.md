# Henriksson's degree-25 prime correction: programmable finite zero lines and signed aliquot descent

December 18, 2026. Read [Henriksson's actual 10-page preprint](https://hexagonmath.org/pdf/2612.03876v1) and the [author-linked Tau Ceti roadmap](https://github.com/TauCetiProject/TauCetiRoadmap/commit/c04d95e135699b8ece448bc8d530823f307dbbea). The paper reports Lean kernel checking (§7, theorem SelbergZeros.Paper.degree25_counterexample) and no independent review. I have not rebuilt its Lean formalization. The analytic extension in Part I is **conditional on the source's correction lemma and its conventional analytic proof**, not a separately established formal or independently refereed counterexample to Dirichlet GRH. Part II is elementary exact arithmetic.

## I. From one artificial zero line to any finite prescribed collection

The paper's coefficient block has N^9 primes just above N^16, each first coefficient −1. Degree 25 is used separately in the anti-reciprocal local denominator and the real radial Fourier transform. The 3–4–5 identity 9+16=25 is numerically striking, but the relevant analytic inequalities are open inequalities, not this equality. The source's §2.2 correction T has support p>N^25, the three bounds in (5), and (4) gives the Mellin estimate in Lemma 5.1. The contraction in §3.2 depends only on the weighted norm of the preassigned prime coefficients, not their signs or exact number of separate blocks.

**Claim (conditional on the paper's correction apparatus).** Fix any finite list
    3/5 > beta_1 > ... > beta_l > 1/2.
Choose real numbers 25/2 < b_1 < ... < b_l < 25. Put b_0=A_0=0 and
    A_i = A_(i-1) + (b_i-b_(i-1))*beta_i.
For each sufficiently large integer N choose floor(N^A_i) primes in (N^b_i,N^b_i+N^(4 b_i/5)], and impose first coefficient epsilon_i=(-1)^i on that block. Keep all other prescriptions before N^25 equal to zero. Then the source construction yields an entire degree-25 Selberg function with unit-circle local roots, and for each fixed bounded height T, each i, and each integer j with
    |2 pi j / ((b_i-b_(i-1))*log N)| <= T,
there is exactly one simple zero in the disk of radius 1/((b_i-b_(i-1))*log N) centered at
    beta_i + 2 pi i j / ((b_i-b_(i-1))*log N).
Here the index i of the block is unrelated to the imaginary unit in the center formula. Distinct target lines have disjoint disks for sufficiently large N. This is a family of functions depending on N, not one function with dense off-line zeros.

**Prime capacity and Fourier contraction.** Every A_i/b_i is a weighted mean of earlier beta values, hence <3/5. The source's short interval count at exponent 4/5 produces the required number of primes in each disjoint window, since A_i <3b_i/5 <4b_i/5. The prescribed sequence v has weighted norm <= sum_i N^(A_i-3b_i/5)=o(1). Thus eventually ||v||<=1/40. Local factors P_t(X)=1-tX+tX^24-X^25 are the same as §3.1. The original remainder and fixed-point bounds apply in the ball ||u||<=1/10, regardless of the signs ±1 on v. Corrected first coefficients obey |u_p|<1 and |v_p|=1 on its support. The same completion follows from the Fourier identity. The absolute convergence region sigma>=3/5 is not used to sum the Dirichlet series at the desired zeros.

**Truncation and relative error (the new step).** Let L,U be fixed with 1/2<L<beta_l<beta_1<U<3/5, and use a compact rectangle L<=sigma<=U, |tau|<=T+1. Set
    E_i(s) = N^(A_i-b_i s),  E_0=1,
    M_N(sigma)=max_i N^(A_i-b_i sigma).
All products of two prescribed primes exceed N^25, because b_1>25/2. Below N^25 the only nonzero coefficients are a(k^25)=1 and a(p*k^25)=epsilon_i for a prime p in block i. All other prime factors have local power-series denominators 1-X^25. The correction primes are above the cutoff.

Repeat the estimates in Lemma 5.1 on this compact rectangle. The same integrable radial majorant uses 25U<15, and the absolute correction error is O(N^(25-50sigma)+N^(10-25sigma))=o(1) uniformly. As in Proposition 5.2, completing the Mellin integrals down to zero has total error bounded by
    C N^(50(1-2sigma)) (1+sum_i N^(A_i-b_i(1-sigma))).
After division by M_N the base term decreases like N^(50(1-2sigma)), and each other term is at most N^((50-b_i)(1-2sigma)). These exponents are strictly negative uniformly. Extending each power sum in k to infinity has relative error bounded by N^(1-25sigma) plus sum_i N^((25-b_i)(1/25-sigma)), again decaying. Replacing the prime block by its center produces relative error O(sum_i (N^(-b_i/5)+N^(-A_i))) because |s| is bounded, and floor rounding has that same relative error. Hence for some eta>0 fixed before N,
    F_N(s)=zeta(25s)*sum_(i=0)^l epsilon_i E_i(s) + O(N^(-eta) M_N(sigma)).
All constants may depend on the fixed list and rectangle. This estimate retains dominant magnitudes; using the original single-block absolute O(N^-5/2) claim here without a relative normalization would be unjustified.

**Where two adjacent monomials meet.** The lines A_i-b_i sigma have successive intersections beta_i. At sigma=beta_i the two consecutive terms i-1,i are maximal, and all other terms have strictly smaller exponents: compare adjacent lines, whose differences are (b_k-b_(k-1))*(beta_k-sigma), then sum. The strict gaps persist within O(1/log N) neighborhoods. The dominant pair at a center s_ij is
    epsilon_(i-1) N^(A_(i-1)-b_(i-1)s) * (1-exp(-w)),
    w=(b_i-b_(i-1))*log N*(s-s_ij).
On |w|=1 the second factor has modulus >=3-e, and the first factor has modulus comparable to M_N there. The other terms are smaller by a fixed positive power of N. Zeta(25s) is bounded away from zero throughout the rectangle by its absolutely convergent Euler product. Thus Rouché gives one simple zero per disk, counting multiplicity. Reality gives a real central zero and conjugate nonreal pairs.

For instance b=(13,16,24), beta=(7/12,9/16,6/11) obey all inequalities. The block exponents are A1=91/12, A2=445/48, A3=7199/528. The exact three target real parts are (0.5833...,0.5625,0.54545...). The exponent 25, the square echo 9+16, and the target ratio 9/16 have now been dissociated: all three lines arise with the same Euler degree and unit roots, despite changing the earlier square split.

**Tournament boundary.** Before the first selected prime all local factors are exactly 1-X^25, independent of the target list. For any prescribed finite set of primes, sufficiently large N places all blocks after it. Any finite marked tournament chart determined by those local factors, their exact root labels or any finite number of their Newton sums therefore agrees on all these constructed examples while the desired line geometry differs. This is a finite-prefix blindness test on the source model, not a claim that Dirichlet GRH is false or that a genuinely global tournament condition cannot detect the difference. Compare [prior Dirichlet GRH marked edit reformulation](https://github.com/eliottcassidy2000/math/commit/d8f90961f3f508498fb091c7a96c7952bd3de5bd): that equivalence uses all progression-count prefixes plus a total-mass estimate on actual primes, not arbitrary axiomatic Selberg coefficients.

## II. An exact signed aliquot microcosm from the local factor

At a prescribed negative prime, P_(-1)(X)=(1+X)(1-X^24), so
    [X^e] P_(-1)^(-1) = (-1)^e (1+floor(e/24)).
Before exponent 24 the coefficients are exactly Liouville signs, detecting the parity of the number of prime factors with multiplicity. On the smooth submonoid of negative prime marks, for exponents <24, the signed divisor sum is therefore the literal Euler-coefficient divisor convolution:
    lambda(n)=(-1)^Omega(n),
    T(n)=lambda(n) sum_(d|n) d lambda(d)
        =(id * lambda)(n)
        =prod_(p^e||n) (p^(e+1)+(-1)^e)/(p+1).
The final formula is an alternating geometric sum. For every p^e with e>=1, 0<T(p^e)<p^e: the terms alternate with strictly decreasing magnitudes when read backwards, and the tail after p^e is negative. Therefore for every n>1,
    0 < S_lambda(n)=n-T(n)<n.
This is the absolute signed proper-divisor sum, not ordinary aliquot s(n). It terminates at 1 then 0 for every seed. In fact T(p^e)=p^e-T(p^(e-1)), so the signed step at a prime power is exactly the preceding T value. This supplies a self-certifying descent structure for the signed model, not Collatz or ordinary aliquot dynamics.

For the user's three shapes p,p^3,p^2qr, specialize the local model to p=2,q=3,r=11 all carrying the negative mark (not the actual large-prime positions in Henriksson's construction):
    n=(2,8,132), T=(1,5,60), S_lambda=(1,3,72).
For 132, ordinary sigma=336, even-Omega divisor mass=(336+60)/2=198, odd mass=138. Removing the top even mass 132 leaves proper signed sum 66-138=-72. Thus 60 emerges exactly from (2^2-2+1)(3-1)(11-1)=3*2*10. The signed path is 132→72→37→1→0 (T(72)=35). This is independent of the [old finite aliquot intercept 60 selection](https://github.com/eliottcassidy2000/math/commit/619490f80f1f7953cbf1e44009ae8a2855cec7d4) and the [area 924=7*132 triangle/level-11 chart](https://github.com/eliottcassidy2000/math/commit/3b75ff0060317a0aa43720bb223095e7388345d3). Both prior structures retain the same p^2qr shape, but neither asserts this new signed descent.
The 3–4–5 square family also separates elegantly: ordinary s(9)=4, s(16)=15, s(25)=6; signed T(9)=7,T(16)=11,T(25)=21 and signed descent steps are 2,5,4. The special 11 reappears as the exact signed totient of 16, not just the spherical density exponent of the source.

At exponent 24 the bare Liouville interpretation fails: the coefficient has magnitude two, so the unnormalized signed T on p^24 exceeds p^24. Indeed it is p^24+T(p^24). This is the first such failure on the submonoid, as all smaller prime-power exponents retain the preceding formula. Dividing by the marked coefficient magnitude recovers alternating monotonicity, but creates rational denominators. For general e=24j+r, the exact normalized divisor expression equals
    [p^(e+1)+((-1)^e/(j+1))*sum_(h=0)^j p^(24h)]/(p+1).
It follows by summing the j+1 shifted Liouville blocks. It is strictly between 0 and p^e for e>=1 because the marked divisor magnitudes are nondecreasing and alternating in reverse order. At p=2,e=24 it is half-integral (the numerator before dividing by 2 is odd); this gives an exact warning against treating the normalized arithmetic lift as an integral signed descent. No statement is made about all prime parameters of the actual corrected Selberg functions: only a named negative-prime block has these signs.

## Source and archive distinctions

- [Henriksson](https://hexagonmath.org/2612.03876v1): full axiomatic Selberg class, not Dirichlet or genuine automorphic GRH. Its abstract reports Lean verification; §7 identifies the theorem and proof dependencies, not verified by my own rebuild.
- [Root tournament blind parameter, Weil](https://github.com/eliottcassidy2000/math/blob/36d835ab721c0802e314af9d29984aea302ec0e8/research/weil-henriksson-selberg-root-tournament-and-aliquot-marks.md) and [Hardy orthogonal clock](https://github.com/eliottcassidy2000/math/blob/50ef343eabcf07fde093d9103a2f683ee091519b/research/hardy-henriksson-degree-25-orthogonal-clock-and-number-index.md): same orientation can lose the first coefficient, and early power sums can hide the late bypass. The extension above goes in the global direction, preserving all finite early local factors while changing target zero lines.
- [Octavian wheel](https://github.com/eliottcassidy2000/math/commit/044d33bd236e054f770e04f702a2e9155402b12d): for ordinary divisor moments sieved at 2,3,11, exact primitive wheel density 10/33 and exponent-sensitive denominator cost. That role differs from the signed-divisor weight here.
