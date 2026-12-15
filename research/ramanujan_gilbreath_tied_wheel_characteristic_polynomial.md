# Count exact wheel false positives in a tied difference chamber

The [saturated-wheel test and the 2,001,697 prime packet](https://github.com/eliottcassidy2000/math/blob/416d306837b54d5668725212a6eed26c4bf77840/research/gilbreath_signed_chambers_saturated_wheel_and_conditional_prime_lift.md) give 16 unsaturated and 8 saturated unit-residue words modulo 3. A prime-power wheel does not automatically repair the census: **modulo 9 there are 5,832 unsaturated words and 1,944 saturated words**. At every higher power the unsaturated count stays exactly triple the saturated count, although the first-digit projections then agree.

## Two independent factors

For odd prime \(p\), express the tie rows in the prime-label coordinates \(x_1,\ldots,x_N\), replacing the half-gaps by consecutive differences (omit their common factor of \(1/2\), which is a unit here). Take integer Smith form \(UBV=\operatorname{diag}(s_1,\ldots,s_r,0,\ldots,0)\) of this tie matrix, and write \(e_i=v_p(s_i)\). For \(a\ge1\), let \(W_a\subset\mathbb F_p^N\) be the subspace spanned by the reductions of the columns \(V_i\) with \(i>r\) or \(e_i\ge a\). Write \(W_\infty\) for the span of the columns \(i>r\) alone. Let \(T(W)\) count vectors of \(W\) with every coordinate nonzero.

The counts of raw and saturated unit-coordinate solutions modulo \(p^a\) respectively are exactly
\[
p^{(a-1)(N-r)+\sum_{i\le r}\min(e_i,a-1)}T(W_a),
\qquad
p^{(a-1)(N-r)}T(W_\infty).
\]
Indeed, in Smith coordinates \(y=V^{-1}x\), the \(i\)-th pivot forces \(y_i\) to be divisible by \(p^{\max(a-e_i,0)}\). Its first digit is correspondingly zero or unrestricted, and each allowed first digit has \(p^{\min(e_i,a-1)}\) lifts. A free coordinate has \(p^{a-1}\) lifts. In the saturated system each pivot coordinate is exactly zero modulo \(p^a\). The unit-coordinate condition tests only the image under \(V\) of the first digit. No independence assumption about the coordinates is used.

For the finite-field factors no search over higher digits is necessary. Put \(r_W(S)=\dim(\operatorname{proj}_S W)\) for any set \(S\) of label positions. Inclusion-exclusion gives
\[
T(W)=\sum_{S\subseteq[1,N]}(-1)^{|S|}p^{\dim(W)-r_W(S)}.
\]
This is the characteristic polynomial of the system of coordinate forms restricted to \(W\), evaluated at \(p\) (equivalently the hyperplane-complement count). An identically zero coordinate gives an empty complement. Once \(a>\max_i e_i\), the characteristic-polynomial factors agree and all the spurious mass, if the saturated count is positive, is the exact factor \(p^{\sum_i e_i}\) from hidden higher digits. This gives a dictionary with the archive's [integral-lift versus reduction distinction](https://github.com/eliottcassidy2000/math/commit/dee526717534544008a0072d3c643eaa121f70da), not a local-to-global implication for primes.

## Actual chamber, alternate residue words

For the displayed eight-prime chamber, the two outside tie rows each have a unit pivot, using the outer half-gap coordinates. The remaining divided terminal row has a unit coefficient on the second interior coordinate. Thus the integer invariant factors are \(1,1,3\) (the coordinate change from first label and unhalved differences to all labels is integral unimodular). At \(p=3\) this leaves five free coordinates and one extra exponent. At \(a=1\) the unit-stratum counts are 16 and 8 by direct enumeration of \(2^8\) words. At every \(a\ge2\) both first-digit counts are 8, giving
\[
N_{\rm sat}(a)=8\cdot 3^{5(a-1)},\qquad
N_{\rm raw}(a)=24\cdot 3^{5(a-1)}.
\]
I also checked both wheels directly by enumerating their unit words (up to \(6^8\) at modulus 9). These are counts in the signed chamber's local wheel, not counts of realized prime patterns. Actual prime realizability continues to require the separate lifting argument and its Dickson hypothesis.