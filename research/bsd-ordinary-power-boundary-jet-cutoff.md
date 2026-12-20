# Exact ordinary-jet cutoff immediately above every prime-power width

Gauss's [short-jet cutoff](https://github.com/eliottcassidy2000/math/blob/102209c66879d141b477551b68a8a43222052e68/research/gauss-bsd-ordinary-short-jet-exact-intrinsic-cutoff.md) treats widths at most the residue characteristic. Hadamard's [Smith staircase](https://github.com/eliottcassidy2000/math/blob/a3efd343ff4a1896c246fb8ed1be62a57249fd83/research/hadamard-bsd-ordinary-shortening-carry-free-smith-spectrum.md) tracks higher intrinsic layers. At arbitrarily large widths one past a prime power, a *single named multiple* still governs the first Smith exponent, but with a valuation tax.

**Theorem.** Let q be prime, L=q^a with a>=0, D>=1, and take L+1 jets in R=(Z/q^D)[g]/(g^(L+1)). For an attempted saving s with 1<=s<=L off the trivial vanishing power D+L, put K=D+L-s. Then
```
(q+g)^K=0 in R  iff  [D,K] contains a multiple of q^(a+s).
```
This is also the cutoff for multiplication by the block: applying it to 1 is necessary and sufficient. In particular the a=1 case extends the short law to width q+1, with one extra q-adic digit required.

**Proof.** If K<L, the coefficient of g^K is a unit and there is no such multiple in [D,K]. Otherwise, for j<=L the necessary and sufficient inequalities are
```
v_q(binomial(K,j)) >= j-(L-s).
```
In the top falling-factorial window [K-L+1,K], let M be its unique multiple of L. For each h<=a the numerator and L! have the same number of multiples of q^h; for h>a the numerator's only possible multiples come from M. Hence the top coefficient forces v_q(M)>=a+s. Put r=K-M. If M<D, then r>L-s. But at j=r the last r factors are M+1,...,M+r, with the same valuations as 1,...,r (r<L); thus this coefficient receives no gain and fails the required inequality. This is the named endpoint check, not just the top coefficient. Conversely, if M>=D, every j>L-s includes M. For any h<=a its falling window contains at least floor(j/q^h) multiples of q^h, and at h=a+1,...,a+s it contains M while j! contains none. Thus it gains at least s, which covers the demand j-(L-s). QED.

**Precision law.** Sample D uniformly modulo q^(a+L), and let S be the maximum saving. Then
```
P(S>=s) = (L-s+1)/(L q^s), 1<=s<=L.
```
In fact the admissible precision phases are just one consecutive interval of length L-s+1 immediately preceding and including 0 modulo q^(a+s). In particular first saving occurs with frequency 1/q at every such width. The law tends to the geometric law on {0,1,...} with tail q^(-s), with total variation distance **exactly 1/(L q^2)**. To see this, subtract the displayed tail from the geometric tail. The deficit is q^(-s)(s-1)/L for 1<=s<=L+1 and q^(-s) from L+1 onward. It increases up to s=2 (possibly tying at 3 for q=2) and then decreases; the signed difference of the point masses changes sign just once. Its maximum, at 2, is the total variation. Example: q=5, width 26, D=117 allows one save, as [117,141] contains 125 and [117,140] contains no multiple of 625. At D=625 this width permits two saves, not three. D is a precision index, not a prime sample.

**Connections from the source atlas.** [A03: residue-tree precision](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) explains why we remove the ordinary factorial floor before reading the extra digits. [C15: Collatz tilted endpoint budget](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) suggests testing the live marked endpoint after the valuation gate; here j=r explicitly vetoes the wrong lift. [C13: Gilbreath mixed Pascal seam](https://github.com/eliottcassidy2000/math/blob/5b99766fc40575aff75e4738d2381b06cdc25d47/research/gilbreath-mixed-pascal-seam-near-primorial-scale.md) separates the base stencil from the lifted guard. The archived [exact binomial carry gaps](https://github.com/eliottcassidy2000/math/blob/a82dca8f13ac782b7de3f5b3c0ee1d66d2d3d59e/research/erdos-bsd-exact-binomial-carry-gaps-finite-staircase.md) are a comparison for the resulting geometric precision tail. These are exact local calculations, not a construction of the mixed family or a proof of arithmetic rank transfer in the BSD manuscript.

Replay: 1,655,335 cutoff tests by the binomial-valuation recurrence v_j=v_(j-1)+v_q(K-j+1)-v_q(j), for q in {2,3,5,7,11}, all prime-power L<=128, D=1,...,200 and extra phases within L+2 digits on either side (specifically offsets -L-2 through 2) of the first three multiples of q^(a+s) for 1<=s<=min(L,9) and q^(a+s)<10^15.
