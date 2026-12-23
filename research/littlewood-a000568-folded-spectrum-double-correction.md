# Folded A000568 Fourier spectrum: the first symmetric correction

2026-12-23. Independent continuation of Euler/Riemann's signed Walsh
Burnside spectrum and transposition asymptotic. This is an exact asymptotic
for the multiplicity-weighted quotient, not for the simple metagraph.

Write N=binom(n,2), P_n(z)=sum_k m_k(n) z^k, where m_k is the dimension
of invariant Walsh degree k for the labeled tournament cube. Sample K with
probability m_k/P_n(1), and let K_sym independently choose K or N-K with
equal probability. Then

    TV(Law(K_sym), Bin(N,1/2))
       ~ 96 phi(1) n^2 4^(-n),
    phi(1)=exp(-1/2)/sqrt(2*pi).

Equivalently, forgetting the side of the spectral midpoint produces
the same TV distance for |K-N/2| versus the folded binomial law.
The constant is 23.2291895538... . All odd permutation corrections cancel
exactly in this reflection. Remarkably the two surviving leading even
cycle types have the SAME sign and contribute in ratio 2:1:
3-cycles contribute 64 phi(1), double transpositions 32 phi(1).

## 1. The projection

For a permutation sigma, its signed Walsh trace polynomial is
P_sigma(z)=product_O(1+eps_O z^|O|), over unordered edge orbits,
where eps_O is -1 exactly when the return interchanges endpoints.
The product of all eps_O is sign(sigma), since the total orientation
sign counts inversions. Thus z^N P_sigma(1/z)=sign(sigma)P_sigma(z).
The symmetrized generating function is exactly (1/n!) times the sum
of P_sigma over even permutations. In particular all transpositions
disappear, rather than merely cancelling at z=1. This folding is
different from selecting even Walsh degrees (converse parity).

Set p_N to the binomial probability vector. Scale the numerator by
n!/2^N, so the identity contributes p_N. For three-cycles,
F3=binom(n-3,2), H=n-2, P_sigma=(1+z)^F3(1+z^3)^H.
The contribution is A Q with
A=2 binom(n,3) 2^(-2n+4), and Q=Law(Bin(F3,1/2)+3 Bin(H,1/2)).
For two disjoint transpositions,
F4=binom(n-4,2), J=2n-6,
P_sigma=(1-z)^2(1+z)^F4(1+z^2)^J.
The contribution is B Delta^2 U, where
B=3 binom(n,4) 2^(-2n+4),
U=Law(Bin(F4,1/2)+2 Bin(J,1/2)).
Here Delta has polynomial multiplier (1-z), and U has total degree N-2.
All random summands are independent. Its contribution has zero total mass.

## 2. The remaining permutations are negligible in L1

For support s, at least s(2n-s-2)/2 unordered edges move, each
nontrivial orbit losing at least half its edges compared with singleton
orbits. Hence 2^(-N)||P_sigma||_1 <= 2^(-s(2n-s-2)/4).
The sum over s>=5 is o(n^2 4^-n), since there are at most n^s
permutations with this support. Split 5<=s<=n/4, where the exponent
is at least (7n/16-1/2)s, and s>n/4, where the loss is Omega(n^2).
There are no other nonidentity even permutations with support <5.
Thus the normalizer equals 1+A+o(n^2 4^-n).

## 3. Second difference, not a first difference

Write V=p_(N-2). The identity

    (1+z^3)/2 - ((1+z)/2)^3
       = (3/4)(1-z)^2 (1+z)/2

allows a telescoping replacement of the H cubic Bernoulli packets,
one at a time. Every resulting difference is (3/4) Delta^2 of a
probability vector W_i with shared Bin(F3,1/2) summand and remaining
summands of total degrees 3H-2 and variance O(n). Thus

    Q-p_N = (3/4) H Delta^2 V + O_L1(n^(-3/2)).

To verify the error: W_i and V share Bin(F3,1/2), with remaining
variables of same mean and both variance O(n). Couple those variables
independently. The expected absolute integer shift is O(sqrt n).
The translation inequality bounds their second-difference discrepancy
by O(sqrt n)||Delta^3 Bin(F3,1/2)||_1=O(n^-5/2).
For the last bound split F3 into three nearly equal independent binomials,
each having first difference L1=2 max pmf=O(1/n).
Summing H terms gives O(n^-3/2).
Likewise Delta^2 U=Delta^2 V+O_L1(n^-5/2), sharing F4.

After normalizing, the signed correction to p_N in L1 is consequently

    [(3/4) H A + B] Delta^2 V + o_L1(n^2 4^-n)
      = (6+o(1)) n^4 4^-n Delta^2 V + o_L1(n^2 4^-n).

The coefficients are 4 and 2 separately. The shared second-difference
shape has positive tails and a negative center.

## 4. The exact Gaussian constant

For K_0~Bin(N,1/2), the finite identity

    Delta^2 V(k)/p_N(k)
       = 4 ((N-2k)^2-N)/(N(N-1))

gives ||Delta^2 V||_1=4/(N-1) E|Z_N^2-1|,
Z_N=(N-2K_0)/sqrt N. The CLT and bounded fourth moments give convergence
of the expectation to E|Z^2-1|=4 phi(1). Thus the L1 norm is
(32+o(1))phi(1)/n^2, and dividing by two gives the theorem.

Since both folded laws are symmetric, reflection quotient by the
two-point orbits k~N-k preserves their TV exactly, including the
singleton central level.

## 5. Exact finite control

Cycle-type enumeration using integer polynomials, retaining only
even permutations, and exact normalization gives n-scaled TV
TV*4^n/n^2 at n=6,8,10,12,16,20,24 respectively
8.974206349, 14.926690815, 10.330706055, 10.999191598, 12.926415876, 14.358789464, 15.450095797.
The two-leading-type approximation at n=30,50,80 gives
16.647177,18.887698,20.357938, approaching 23.22918955.
This slower finite approach should not be mistaken for a different exponent.

Archive roots:
- [THM-511](../01-canon/theorems/THM-511-converse-parity-fourier-levels.md):
  Fourier degree parity is converse, but complementing support is a
  different involution; the latter isolates the determinant character here.
- [THM-3380 fugacity witness](../04-computation/tournament_deletion_layer_fugacity_witness_thm3380.py):
  specializing one fugacity can erase a first structural difference;
  folding here erases an entire cycle family and exposes the next two.
- [March S67k H-Pfaffian gap](../04-computation/pfaffian_gap_structure.py):
  separating symmetric and alternating registers is precisely the
  distinction between the degree law and its midpoint fold.
