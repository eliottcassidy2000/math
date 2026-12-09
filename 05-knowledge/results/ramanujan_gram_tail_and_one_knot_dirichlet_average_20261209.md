# Ramanujan-style Gram gluing, dilation cost, and one marked prime-knot chain

**Status:** exact three-point and all-pair Gram tests, exact finite prime-filter norms in the stated Hilbert space, and a longer single-family prime-knot filter with a better explicit conditional margin. No independent proof of RH.

This continues the [binary square and two tournament tilings](binary_clock_paley_mahler_20261207/README.md), [pointed response table](pointed_fate_tables_and_directional_tournament_probes_20261209.md), [Ramanujan tetrahedral series](ramanujan_ogg_torsion_flags_20261203/README.md), and [one-family two-tap proof](rh_one_family_rational_two_tap_20261209.md).

## 1. Every pair can be genuine and the assembled Gram still false

For the Ramanujan sum c_q, the kernel c_q(i−j) is a Gram: take vectors indexed by unit residues a mod q, with entries exp(2πiai/q). In particular the normalized positive kernel

    K(d) = (c_2(d) + c_3(d)/2)/2

has K(0)=1, K(1)=−3/4, K(2)=1/4. Assigning lag one independently to each of the three pairs gives the candidate Gram with diagonal 1 and all three off-diagonals −3/4. All two-point determinants are 7/16>0, but its eigenvalues are 7/4,7/4,−1/2 and determinant −49/32. Each pair is an honest Ramanujan-kernel probe; they do not use a common triple of lag labels. Similarly each pair is realizable by binary sign records with uniform marginals, but the triple cannot use one common binary matrix. An actual matrix of signs (or ordinary binary incidence) always has a positive semidefinite real Gram.

Here is an exact tournament version. On one marked vertex set take the two orientation tilings T,U and let e_ij be +1 if their arrow agrees and −1 otherwise. This is a symmetric **relative** sign, with e_ii=1. Set

    G_r = (1−r)I+r E,      1/2<r<1.

All two-point minors strictly pass. Yet G_r is positive semidefinite **iff the two charts differ by a vertex switch** (reverse exactly the arrows across a cut). In proof, if some triangle has negative relative product, a common row-and-column sign change makes its three off-diagonals −r. Its constant direction has eigenvalue 1−2r<0. If no triangle has negative product, fix a root and put g_i=e_(root,i), g_root=1. Triangle compatibility gives e_ij=g_i g_j. This is exactly a vertex switch, and G_r=(1−r)I+r gg^T is positive definite. This proves a precise three-point gluing rule, not merely an analogy with residual area energy. An actual global matrix determines the labels all at once; local two-row presentations can forget their relative cycle sign.

## 2. The apparent tenth power costs a half power in operator norm

With D_n f(x)=f(nx) on H=L²((0,∞),x^(-20)dx), the substitution u=nx gives norm ||D_n||=n^(19/2). Equivalently put g(t)=e^(−19t/2) f(e^t). Then n^(-10)D_n becomes n^(-1/2) times the unitary shift by log n. Thus the effective weight is **n^(-1/2)**, not n^(-10). This is an operator statement on the specified weighted full half-line, not asserted for a different truncation or norm.

The worst phase is real, even with cancellation signs. For a finite prime set P the squarefree Möbius filter with these dilations is

    M_P = ∏_(p in P) (I−p^(-10) D_p).

After the log change its Fourier multiplier is ∏(1−p^(-1/2)exp(i ξ log p)) up to the Fourier-sign convention. By unique prime factorization the log primes have no nontrivial integral relation; [the Bohr/Kronecker principle](https://arxiv.org/pdf/1306.0403#page=4) gives every torus phase as a limit. Hence both extremes are sharp:

    ||M_P|| = ∏_(p in P)(1+p^(-1/2)),
    inf_{||f||=1} ||M_P f|| = ∏_(p in P)(1−p^(-1/2)).

Möbius signs do not make the family uniformly bounded on this space. These products grow without bound or tend to zero respectively over all primes. The Cesàro mean of the squared multiplier is the smaller product ∏(1+1/p), by orthogonality of distinct log n; it also grows without bound. Confusing that average with the maximum is a second, independent failure mode.

Ramanujan's [1/π scalar series](https://ramanujan.sirinudi.org/Volumes/published/ram06.html) has a legitimately different tail. For consecutive terms proportional to (1103+26390k)(4k)!/[(k!)^4 396^(4k)], the exact ratio is

    [(1103+26390(k+1))/(1103+26390k)]
      · [∏_(l=1)^4(4k+l)/(k+1)^4] / 396^4.

It is uniformly <25/99^4 and tends to 1/99^4. There is genuine geometric contraction of scalar terms, with a certified geometric remainder; the [marked tetrahedral-return reading](ramanujan_ogg_torsion_flags_20261203/README.md) specifies what is being counted. Call a recursion “least resistance” only after measuring the size of its actual remaining object. The π tail can use a scalar ratio; the dilation tail must pay its Jacobian before coefficients are compared.

## 3. Reconcile the margins before building another recursion

The [old three-family result](rh_prime_knots_explicit_cutoff_20261208/README.md) is U(X)>0.0006 sqrt(X), not one canonical 0.0006 p^(3/2) bound. If one chooses to multiply by p and plugs X=p/c with c=5/4,25/4,25, the three respective p^(3/2) coefficients are 0.0006/sqrt(c): about 0.00053666, 0.00024, 0.00012.

For the [one-family two-tap result](rh_one_family_rational_two_tap_20261209.md), V_(19/17)(X)>0.0049 sqrt(X). Its raw area combination is 2rX V_(19/17)(X), r=5/4. At X=p/r this gives the coefficient 0.0098/sqrt(r), about 0.00876539, on raw area. If one compares pV with the earlier pU convention the coefficient is instead 0.0049/sqrt(r), about 0.00438269. The integer-scaled three-area expression in that source is 1088 times the raw area, giving a bound with coefficient about 9.53674. These are the same old certificates in different units, not four independent margins.

## 4. A longer, flat chain preserves the one outgoing family

A tempting recursion is to repeat the optimal two-tap average. Individually the normalized factor |1+t exp(iθ)|/(1+t) is minimized simultaneously at t=1 (its square is 1−4t sin²(θ/2)/(1+t)²). But binomial repetition of (1+sqrt(r) shift) has new positive interior area coefficients already at two repetitions: the first two coefficients have ratio 2 sqrt(r)>r. That would create additional outgoing prime families. Flattening the chain avoids this gluing defect.

Define P(X)=[A(rX)−r²A(X)]/(rX), and for length m

    U_m(X) = (1/m) ∑_(j=0)^(m−1) r^(j/2) P(X/r^j).

Expand m r X U_m. The coefficient of A(rX) is positive; all intermediate coefficients are negative because adjacent weighted area coefficients before subtraction have ratio r^(3/2)<r²; the last coefficient is negative too. Thus only X=p/r is outgoing. Between successive outgoing knots the raw combination is concave. Its normalized Mellin multiplier relative to P is

    (1/m)∑_(j=0)^(m−1) r^(j(1/2−s)).

All zeros lie on Re(s)=1/2. Hence eventual nonnegativity on just X=p/r is still equivalent to RH once a conditional positive margin is supplied: the knots extend the lower bound by concavity, and the one-sided Landau argument of the two-tap note still sees every hypothetical off-line pole. This is not a new proof of RH.

On the [checked RH theorem](https://math.mit.edu/~drew/shortgrh/), the normalized constant square-prime bias b=(2/3)(r−sqrt(r)) is unchanged. The zero mode at ordinate γ is attenuated by the normalized Dirichlet kernel, bounded by min(1,1/[m|sin(γ log(r)/2)|]). Thus for m=16 at r=5/4, the first three positive [certified ordinates](https://www.lmfdb.org/zeros/zeta/Source) suffice to get a useful strict bound. Enclose them by [14.134,14.135], [21.022,21.023], [25.010,25.012]; the respective sines in absolute value exceed .98,.70,.33 (e.g. use .22314355<log r<.22314356). Their removed mass from C=2+γ_E−log(4π)<.046192 exceeds .0177159, while their returned attenuated budget is less than .0016482, using 2/γ_low² in each numerator. Add the inherited normalized area remainder .00013, valid at every queried height once X≥r^15·10^24. Then

    U_16(X)/sqrt(X)
      > (2/3)(r−sqrt(r)) − (r+sqrt(r))(.046192−.0177159+.0016482+.00013)
      > .0163.

At X=p/r, the p U_16 convention gives more than .0145 p^(3/2), on one outgoing family. This is a certified improvement in the normalized margin using the checked RH input, not an unconditional inequality for the unfiltered A. Further fixed m estimates can use the same exact finite-head and remaining-tail rule; choosing longer chains spends more height in the worst queried tap. No claim is made that all ordinates are nonresonant at a particular rational dilation.

The constructive version of a “path of least resistance” here is therefore precise: keep the shared triangle signs for Gram gluing, pay the true operator norm for any many-dilation tail, and use a flat, ordered chain when binomial recursion would open extra primal knots. The π series illustrates a genuine scalar tail certificate, not a shortcut around any of those checks.
