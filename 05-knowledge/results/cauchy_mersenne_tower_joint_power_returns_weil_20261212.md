# All fixed power returns of the Frobenius-fixed completion tower

In [Fermat's compatible tower](https://github.com/eliottcassidy2000/math/commit/a514e725bb8769c41b2ed7569f7ce1439ac4e930), a positive exponent e acts on marked slots by x -> x^e. The sign read of a fixed exponent depends **exactly** on its odd part. As the level grows, any fixed finite list of distinct odd parts has asymptotically independent fair sign reads. Therefore the only fixed power maps giving either identity or a deterministic global color action on the original sign at every sufficiently large level are the powers of two, and their color action is the identity. The non-Frobenius power maps also resist prediction from any fixed finite bank of other odd-part reads.

## Joint law and exact glued Fourier digit

Let Q=2^d for d a power of two, G=F_Q^*, H=F_(sqrt Q)^*, and b_d the patched sign word. Write a finite list of distinct odd parts as s_1,...,s_r, with S=max s_i. Squaring fixes the signs exactly, so it is enough to read these odd parts. Set W(x)=(b_d(x^s_i))_i for a uniformly random x in G. If P_d is its law and U the uniform law on r signs, then
```
||P_d-U||_TV <= (sqrt(2^r-1)/2) * ((S-1)*sqrt(Q)+1)/(Q-1)
                + (sqrt(Q)-1)/(Q-1) * sum_i gcd(s_i,Q-1).
```
This bound is applicable with growing lists too when the right side tends to zero.

To see it, first replace b_d by the raw trace sign chi_d. Every nontrivial Walsh coefficient in the unpatched read law is
```
( S_I(d) - 1 )/(Q-1),
S_I(d) = sum_(x in F_Q) (-1)^Tr(sum_(i in I) x^s_i).
```
The curve y²+y=sum x^s_i has odd polynomial degree s=max_{i in I}s_i and one point at infinity. The [Artin–Schreier genus and Weil bound](https://doi.org/10.1112/S0010437X03100425) yield |S_I(d)| <= (s-1)sqrt(Q), including the linear case with sum zero. The Walsh Parseval and Cauchy–Schwarz inequality yields the first term. The patch is supported on H. Each power preimage of H has size at most gcd(s_i,Q-1)|H| (every nonempty fiber of the power map has exactly gcd(s_i,Q-1) elements). A common-x coupling and a union bound give the second term.

For each fixed list, eventually gcd(s_i,sqrt Q+1)=1 for every i, since the numbers sqrt Q+1 at successive d are distinct Fermat numbers and are pairwise coprime. More generally, at every level where this condition holds, x^s_i belongs to H iff x belongs to H. On H each raw chi_d(x^s_i) is +1 because the field extension has degree two. Define A_I(d)=sum_(x in G) prod_(i in I)b_d(x^s_i). There is then an exact mixed Fourier recursion
```
A_I(d) = S_I(d) - sqrt(Q) + A_I(d/2).
```
Indeed the raw nonzero sum is S_I(d)-1, the patch removes the raw contribution |H|, and adds the old A_I(d/2). This keeps the complete joint law, not just pairwise mismatch. For a fixed bank and a new odd part, its optimal prediction success from those banks is 1/2+O_bank(Q^(-1/2)), by applying the total variation bound to the event that the prediction is correct, even when the predictor is chosen afresh at every level. A power with odd part different from 1 disagrees with each fixed signing of the original label on asymptotically half the slots.

## Fifth and seventh returns on the five-Fermat-prime clock

For e=5,7, use the curves y²+y=x^e+x. Direct trace sums in degrees n=1,2,3 are (2,4,-4) for e=5 and (2,4,2) for e=7. The genus is respectively 2 and 3, so Newton identities with the reciprocal Weil polynomial determine the Frobenius characteristic polynomials
```
P_5(T)=T^4+2T^3+4T²+4T+4,
P_7(T)=T^6+2T^5+4T^4+6T³+8T²+8T+8.
```
Specifically the first power sums of Frobenius eigenvalues are negatives of the displayed trace sums, and reciprocal coefficients follow from pairing eigenvalues by alpha and 2/alpha. At n=8,16,32, the respective power sums are (64,1024,262144) and (-64,0,-65536). For comparison the raw mismatches at those extensions are (2^n+power_sum)/2. At d=4 the patched mismatch count for both e=5 and e=7 is 8 by direct evaluation, with an essential separate base case because 5 divides that level's relative clock factor. Apply the exact gluing formula from d=8 onward. The patched mismatch counts on the d=32 board are:
```
exponent       disagreements on 4,294,967,295 slots
5              2,147,648,168
7              2,147,483,752
```
Direct checks through d=16 (polynomial bases x²+x+1, x⁴+x+1, x⁸+x⁴+x³+x²+1, x^16+x^12+x^3+x+1) give d=8 and 16 patched counts (168,33448) for e=5 and (104,32872) for e=7. Irreducible degree-three polynomial x³+x+1 was used for the extension-three trace sums. d=32 is evaluated using the trace recurrence, not enumeration.

These are exact marked power-label counts, not ordinary tournament edit distances or a construction of an absolute shtuka. This continues the same carousel dictionary through the prior signed arc-swap, defect baseline and retained core archive draws [58028fa](https://github.com/eliottcassidy2000/math/commit/58028fa23f45ca4dd4f98784760129c63246e469), [420295b](https://github.com/eliottcassidy2000/math/commit/420295b08067e03a46efcee31b95f852da3ac0df), [c3f620d](https://github.com/eliottcassidy2000/math/commit/c3f620d8f6509f75a59bc0fbc8e28931017287fc).
