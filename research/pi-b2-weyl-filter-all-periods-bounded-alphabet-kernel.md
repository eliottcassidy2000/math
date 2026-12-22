# B2 Weyl-denominator filter: exact binary and signed kernels at every cyclic period

2026-12-22. This extends Riemann's two-parameter root filter and [the six-clock special case](https://github.com/eliottcassidy2000/math/commit/9b93febcc2e903b8f0716c356c69be438cda078b), with the common-lift issue highlighted by Shannon and Parmenides. It is an exact root-system/CRT dictionary for the decimal 6/7 problem, not a proof of that conjecture.

For positive integers a,b let
    P_(a,b)(T)=(1-T^a)(1-T^b)(1-T^(a+b))(1-T^(2a+b)).
The expansion has positive marks {0,a+2b,3a+b,4a+3b} and negative marks {a,b,3a+3b,4a+2b}, with multiplicity. Direct expansion proves mass at most four on each shore; the diagonal recovers the degree-seven polynomial. Thus for two clean decimals x,x', equality of P_(a,b)(10)x and P_(a,b)(10)x' modulo 1 is exactly P_(a,b)(T)(u-u')=0 digitwise on their binary tapes: the signed output difference has digits in [-8,8], absolute total <=8/9, and if nonzero its leading digit dominates the possible later tail. There is no carry ambiguity. The kernel for binary zero images and for their ternary differences can therefore be counted exactly.

## 1. CRT geometry of the kernel

Initially assume gcd(a,b)=1. The bounded real solutions of P_(a,b)(T)f=0 on a one-sided infinite tape are sums of functions periodic with periods a,b,a+b,2a+b. This follows from the constant-coefficient recurrence: all characteristic roots are roots of unity, and boundedness removes polynomial factors attached to repeated roots. A finite cyclic solution has exactly the same Fourier description, with each root period replaced by its gcd with the cycle length.

Let the four effective periods be A,B,C,E. They are pairwise coprime except gcd(B,E) can equal 2 (all pair gcds checked directly from the four root linear forms and gcd(a,b)=1). Thus:

* If gcd(B,E)=1, CRT identifies the joint clock with the product of four independent cyclic coordinates. Every kernel function is a sum f_A(i)+f_B(j)+f_C(k)+f_E(l). In particular, knowing only individual periodicity without the common product would miss the range constraint.
* If gcd(B,E)=2, the two even coordinates share exactly one parity. For each parity r, the residual coordinates of periods B/2,E/2 are independent of each other and of the odd coordinates A,C. The kernel functions are f_A(i)+f_C(k)+g_B(r,j)+g_E(r,l). The two odd functions must be shared between the parity sheets; only the even functions can be separately chosen on each sheet. This distinction is the exact obstruction to naive independent root gluing.

The additive components have a unique normalization with each univariate minimum zero and a single overall constant (or one constant for each parity sheet). They are integer-valued when the full tape is integer-valued: changing just one independent CRT coordinate gives an integer difference. Their ranges add exactly on a common product.

## 2. Explicit formula for any bounded integer alphabet

For an alphabet of K consecutive integers, translating by a constant does not affect the kernel. Define
    H(n,0)=1,
    H(n,r)=(r+1)^n-2r^n+(r-1)^n for r>=1.
This is the number of n-point integer functions with minimum zero and maximum r, by inclusion-exclusion. Define the independent-coordinate count
    L_s(n_1,...,n_j) =
      sum_(r_1+...+r_j<=s) (s+1-sum r_i) product_i H(n_i,r_i).
The last factor chooses the common offset from an interval of s+1 values. Thus the number N_K(A,B,C,E) for the normalized CRT clock is
    gcd(B,E)=1: L_(K-1)(A,B,C,E);
    gcd(B,E)=2:
      sum_(r+t<=K-1) H(A,r) H(C,t)
                       [L_(K-1-r-t)(B/2,E/2)]^2.
In the second expression the two odd functions spend the same range budget on both parity sheets; the remaining budget belongs independently to each even sheet. This is exact for both the integer-valued ternary shadow and the binary input, without linear relaxation.

For arbitrary a,b and marked period T, let g=gcd(a,b), g0=gcd(g,T), d=T/g0, a'=a/g,b'=b/g. The shift by g breaks the T-cycle into g0 cycles of length d, each independently governed by
    A=gcd(a',d), B=gcd(b',d),
    C=gcd(a'+b',d), E=gcd(2a'+b',d).
Therefore the full count of labelled K-alphabet kernel tapes with period dividing T is exactly N_K(A,B,C,E)^g0. Ordinary Möbius inversion yields all least-period counts. The same formulas with d replaced by the full lcm of normalized root periods count bounded infinite tapes on each of the g lanes.

## 3. Binary and ternary closed forms

In the independent case a binary kernel function varies along at most one root coordinate, because two nonconstant independent components already require three distinct integer heights. Consequently
    N_2=2^A+2^B+2^C+2^E-6.
In the parity-sharing case,
    N_2=(2^(B/2)+2^(E/2)-2)^2 + (2^A-2)+(2^C-2).
The first term permits different even-coordinate binary choices on the two parity sheets; the two remaining terms are nonconstant common odd-coordinate words. Thus the formula includes genuinely mixed parity-sheet configurations, but not illegal mixtures of two independent varying odd roots.

For ternary alphabets in the independent case put U_i=2^n_i-2 and V_i=3^n_i-2*2^n_i+1. Then
    N_3=3+2 sum U_i+sum V_i+sum_(i<j) U_i U_j.
The last term is the exact additional two-coordinate variation in the signed shadow, whereas the binary lift allows only one. The general formula above also gives ternary parity-gluing counts.

Examples at the full marked clock (a,b,T):
    (1,1,6): binary 10, ternary 45.
    (1,2,12): binary 22, ternary 189.
    (2,1,30): binary 40, ternary 525.
    (1,3,60): binary 52, ternary 1029.
The period-six fiber's 45 ternary kernel states thus arise directly from the four-root formula, and the split 2/3 turn is mathematically literal. The B2 anisotropic choice (1,2) increases the signed but not freely compatible directions in a way that cannot be read from merely the larger lcm.

## 4. Reproducible finite audit

Binary counts for a,b<=5, T<=12 and ternary counts for a,b<=5, T<=9 were exhaustively checked (525 independent parameter tests). A replay can enumerate alphabet words, fold the polynomial coefficient array modulo T, and for each cyclic translate test the exact integer convolution. The formula held in all cases. The infinite and finite-period theorems above are analytic; the audit is independent evidence.

For example for (a,b)=(1,2) effective periods 1,2,3,4 share only parity. The even-sheet count is 2^1+2^2-2=4 in each sheet; the odd-coordinate branches add 2^3-2=6, giving 22. The count differs from the sum one would obtain by treating the even sheets as four independent root coordinates.

## 5. Fresh historical roots

* [March Jones/roots of unity and ADE triality](https://github.com/eliottcassidy2000/math/commit/0283b396f19398a22523ce9a042749d2840a74ba): root frequencies and Dynkin symmetries motivate retaining the four root periods as actual components, rather than numerical echoes.
* [March ramified 15 and eigenvalue CRT components](https://github.com/eliottcassidy2000/math/commit/eca69d305859831803f2d4f2dcb5e28674658281): distinguish independent coordinates from a shared local factor; here that factor is exactly 2.
* [March structural-versus-coincidental tournament counts](https://github.com/eliottcassidy2000/math/commit/0c1f6405894b6ebdb9f176e7d9a66db4491d4877): the layer decomposition is reliable only with a proof, and this new binary/ternary count is an exact range-budget statement, not an empirical 3-to-5 cascade.

The next step for the digit problem is to use these shared parity constraints in the finite-prefix decoder for anisotropic filters, not just count homogeneous cyclic kernels. A pi-specific approximation remains missing.
