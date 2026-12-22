# Degree-two Smith/cofactor reconstruction of the entire Collatz word

Status: exact finite-word reconstruction. Extends the [affine Smith-height theorem](https://github.com/eliottcassidy2000/math/commit/48413df9c9d466459ebcb275010632c450659521) and the seminar's repeated-table return comparison; not a proof of every integer's descent.

## Reconstruction theorem

For any nonempty shortcut Collatz word of length k, with o odd steps and earned carry C, put A=3^o, D=2^k. Use its degree-two integral homogeneous pullback minus D²I. Retain just the two nonzero Smith factors (s1,s2) and the primitive left cofactor line L=(Q²,PQ,P²), where Q>0 and P/Q is the signed rational fixed point.

Then the entire marked binary word is uniquely reconstructed:

    g=s1,
    D=2^v2(s2),
    A=s2/(Dg)−D,
    C=(D−A)P/Q.

Indeed A is odd and D is even, so g=gcd(A−D,C) and A+D are odd. The degree-two Smith formula gives s2=Dg(A+D). The normalized cofactor line determines P/Q (even if P=0). These data recover A,D,C and k,o. No factorization of the odd part of s2 is required.

Next solve r ≡ −A^(−1) C mod D. The initial parity address r in [0,D) determines the whole word: run k shortcut steps on any integer with this residue (choose a positive representative if desired). To prove directly that the result is the original word, the defining equation Ax+C≡0 mod 2^k implies the first parity because C modulo 2 is the first odd/even bit. After this first actual integer step, the suffix equation has denominator 2^(k−1); repeat inductively. Thus the packet is not merely a scalar orbit-period observation. It is an injective integral receipt for every finite binary address. This also applies to a fixed signed rail with its sign known; if C is nonzero the carry sign itself names the rail. An all-even word carries no rail-dependent operation.

## Stronger no-go for selected prime return clocks

Consider the two signed table maps discussed by Riemann:

    phi_+ (m)=(9m+19s)/8,
    phi_- (m)=(9m+27s)/16,  s∈{−1,1}.

They have opposite aligned height trend on sufficiently large positive m on the plus rail. They have g=1 and, for p=23,47,89,257, common multiplicative orders 11,23,44,128 with exact first-lift valuations 1 in both cases (direct powers 9^r−D^r). Therefore at *every symmetric degree d* their local nonzero Smith multisets at each of those four odd primes are identical, not just the repeated-table periods.

To see this in general when p∤AD, let r be the multiplicative order of a=A/D mod p. If r>1, then

    v_p(U_j) = 0                         if r does not divide j,
              v_p(a^r−1)+v_p(j/r)      otherwise.

The denominator A−D is a unit and odd-prime LTE proves the formula. If r=1, v_p(U_j)=v_p(j), independent even of the extra multiplier depth. Thus moving through all symmetric degrees cannot rescue this finite-prime Smith shadow. In the above pair the degree-two global nonzero factors are (1,136) and (1,400) respectively; their primitive cofactor lines are (1,−19s,361) and (49,189s,729). The joint global mark distinguishes them immediately.

## Rotation transport: an exact common determinant and changing height

For a nonconstant actual shortcut word, its cyclic rotations have the same A,D, but generally different carries C_i and rational fixed points P_i/Q_i. Each C_i is integral and Q_i divides |D−A|, which is coprime to both 2 and 3 (if o=0 the sole fixed point is 0 and the conclusion is trivial). The successor of a rotation's fixed point under its first branch is the next rotation's fixed point. Its denominator is unchanged: affine numerator 3^epsilon P_i+epsilon Q_i remains coprime to Q_i; division by 2 cannot introduce 2 because the next rotation's denominator is odd. Hence all Q_i are the same Q and all gcd(A−D,C_i)=|D−A|/Q are the same g.

The entire Smith spectrum and comparison-minor gcd are thus invariant under cycling the word at every degree, while the primitive cofactor line moves by the named affine step. The integer numerator orbit obeys

    P_(i+1)=(3^epsilon_i P_i+epsilon_i Q)/2,
    P_i ≡ epsilon_i (mod 2).

This is exactly an integer orbit of the generalized shortcut map 3x+Q, with its own minimal positive scaling constant Q. The denominator Q is the minimal positive multiplier which makes the rational periodic orbit integral, since its reduced denominator is Q at every rotation. Conversely every such word produces this marked minimal integer-scaled periodic orbit. The actual height ratio between cofactor lines is (max(Q,|P_(i+1)|)/max(Q,|P_i|))^d; it need not be 1 despite all local Smith factors agreeing. This is an exact finite model of gluing together charts while carrying a genuinely moving archimedean mark.

## Three archival connections

- [October Farey/Mandelbrot Collatz parity angles and free cycles](https://github.com/eliottcassidy2000/math/commit/836cb689df8f365bf6e0b9aca036501331c50cba): the generalized constant D−A can realize a scaled periodic word; the quotient by g now identifies its unique minimal positive denominator. This adds a Smith observer and specifies which rotation mark moves.
- [Exact first-entry times in every parity cylinder](https://github.com/eliottcassidy2000/math/commit/43cee5b731a84e62169d9dbeaeb3bed7b2abd38c): the same parity cylinder can contain arbitrarily delayed first entries. Recovering the entire word using degree two gives a necessary receipt, not a universal bound on its required length.
- [Lucas reciprocal carrier and named clock audit](https://github.com/eliottcassidy2000/math/commit/0ad97ecb7af7f867b5785fdedea0c61ea12ad71b): order and valuations must be read on the correct marked operator, not a scalar period count. The four-prime example establishes exactly equal symmetric-power spectra despite opposite height behavior.

This closes word-level *reconstruction*, including exact rotation compatibility. The missing goal is a proof that every stabilized positive integer address admits a finite decreasing word. None of the finite or infinite fixed-prime receipt shadows above supplies that global assertion.
