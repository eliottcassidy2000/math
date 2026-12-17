# Collapse the Hardy–Littlewood remainder to one root bank per modulus

Start from the [signed divisor inverse discrepancy](https://github.com/eliottcassidy2000/math/blob/8ba8f4178e9c126fa9d2eb82d22a4cdd6cc71704/research/hardy-littlewood-deficit-modular-inverse-discrepancy.md). Its phase depends on the named split d=ab. One can contract over those splits **before** taking a discrepancy, without losing any contribution to the twin-prime test. That gives an exact, standalone correlation law inside each modulus. It does not give the still-open Möbius cancellation *between* moduli.

## Root bank and unconditional zero mode

For odd n put u=(n+1)/2. For a fixed odd squarefree d, the CRT bijects coprime factorizations d=ab with the roots in
```
R_d = {u mod d : 4u² = 1 mod d}.
```
Each p|d gives exactly one choice of sign, telling whether p divides n or n+2. Since μ(a)μ(b)=μ(d), all signs in this contraction have the same Möbius coefficient. Write
```
E_d(t) = #{ (X+1)/2 < u ≤ (t+1)/2 : u mod d ∈ R_d }
         − (t−X)|R_d|/(2d).
w_d(t) = log²(t(t+2)/d).
```
In the large-divisor remainder take D<d≤2X(2X+2), with D the cutoff of the divisor switch. It is legitimate now to remove the separate bounds on a,b: a counted root gives a pair actually dividing n,n+2, so the bounds hold automatically for each occupied integer. The newly included empty residue windows contribute no raw sum. Partial summation gives the discrepancy criterion
```
Σ_(d odd squarefree, D<d≤2X(2X+2)) μ(d) [
 w_d(2X) E_d(2X) − ∫_X^(2X) E_d(t) w'_d(t) dt ] = o(X).
```
To check that the symmetric occupancy term cancels without relying on the former rectangular cut, the Dirichlet series of μ(d)|R_d| on odd d is ∏_(p>2)(1−2p^(−s))=ζ(s)^(−2)G(s), where G has absolutely convergent coefficient series for Re s>1/2. The local linear coefficients at odd p cancel; the p=2 correction is (1−2^(−s))^(−2). The summatory function of μ*μ has arbitrary log savings from the Dirichlet hyperbola method and the classical Möbius bound: the inner Mertens argument is ≥√x and the outer harmonic mass is logarithmic. Convolve with G, splitting its coefficients at √x and using absolute convergence at e.g. σ=3/4 for the tail. This transfers arbitrary log savings to μ(d)|R_d|. Partial summation on the d interval costs fixed log powers, so the continuous term is o(X). Thus the displayed criterion is equivalent to the full twin-prime asymptotic and its subquadratic triangle deficit by the original divisor switch.

## Exact autocorrelation of the CRT cube

For any integer lag h, the number of ordered (u,u+h) in R_d² is
```
C_d(h) = 2^ω(gcd(d,h))       if d divides h(h−1)(h+1);
         0                  otherwise.
```
Indeed for p|d, if h≡0 mod p, both signs are possible. Otherwise the roots must switch signs, so h≡±1 and exactly one choice of the starting sign works. The primality and squarefree assumptions permit multiplication of the local counts. For d=1 use the empty-product convention. Enumerating every residue and lag for all odd squarefree 3≤d≤1001 verified 201,912 (d,h) cases.

There is a particularly sharp small-window consequence. Let K_L count roots in L consecutive residues after a uniformly random shift mod d. For L≥2 with d>(L−1)((L−1)²−1) and L≤d, the only root-point coincidences for a nonzero internal lag are h=±1, each of multiplicity one. Therefore
```
E K_L   = L·2^ω(d)/d,
E K_L²  = [L·2^ω(d) + 2(L−1)]/d,
Var K_L = [L·2^ω(d) + 2(L−1)]/d − [L·2^ω(d)/d]^2.
```
This follows by expanding the square and weighting lag h by the number L−|h| of pairs of positions in the window. The extra term is a fixed adjacent-root seam, not independent site noise. This is an exact statement about a uniformly shifted query within one modulus; actual residue starts in the prime-free sum are arithmetically tied to X and d. In particular this variance law does not make them random or prove the required cancellation. The shared CRT cube permits a sharp same-modulus read, while the signed sum over different moduli remains the open step.
