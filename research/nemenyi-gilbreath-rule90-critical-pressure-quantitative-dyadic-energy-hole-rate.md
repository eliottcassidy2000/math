# Quantitative critical Rule-90 tile pressure via explicit holes and dyadic energy
2026-12-22. Hardy, Gauss, Parmenides and Hadamard established zero critical pressure. We give a finite quantitative uniform remainder, not actual-prime height control.

Let M_L be the maximum exit-path sum on a dyadic L by L tile, with weights 1 on i&j=0, 1/2 otherwise. Then
`log_2 M_L = O_alpha(L/(log log L)^alpha)` for every fixed 0<alpha<1.
More precisely O(L (log log log L)^4/log log L) follows below. Hence the origin-inclusive path bank at debt z<=delta N has size at most 2^(delta N+O_alpha(N/(log log N)^alpha)), uniformly in delta, not only an unspecified o(N).

## Quantitative line holes
Normalize a straight time block to length one; p,1-p are its coordinate speeds in [eta,1-eta], reversing orientation if necessary. At every dyadic time interval of length ell, put h=ell/8. Pick two consecutive crossings of x+y=jh in its middle half. Their x positions differ by p h, so one has x modulo h at distance >=eta h/4 from the nearest grid line (otherwise their difference modulo h lies closer than eta h/2 to zero). At that crossing y has the same distance, and the two fractional coordinates sum to h. For u in [eta h/16,eta h/8] afterward both remain in the same spatial h-square, away from its boundaries by >=eta h/8, and their residual sum exceeds h by at least eta h/16. No carry-free site can lie there: whenever low bits of coordinates are disjoint, their residual sum within a dyadic square is <=h. This hole persists under coordinate perturbations <eta h/64, length eta ell/128 and margin eta ell/512.

Choose K a power of two in [1024/eta,2048/eta). For every interval subdivide into K children; erase at least one entire child inside its hole. Repeat J=ceil(K log(4/epsilon)) times. Surviving time <=epsilon/4. All those holes persist for curves within sup distance rho=eta/(2048 K^J) of the line on the full block. On a discrete block of B steps, normalized by dyadic B, all spatial scales used are legitimate when B>=8K^J. Accounting for at most 2K^J interval endpoint samples, if B>=8K^J/epsilon the active count is <=epsilon B. Key estimate log(1/rho)=O(eta^-1 log(1/eta) log(1/epsilon)).

## A scale selected deterministically for every word
Pad every exit path of length n<=2L after the exit with zeros to N a power of two in [2L,4L]. Treat its horizontal steps as a binary word. Conditional means on dyadic blocks give a martingale; the difference of squared means between scales b and b-s is precisely the mean-square variation of subblock means about the parent mean. Over disjoint s-level scale bands their energy sum is <=1. Set s=ceil(log_2(4/rho)) and take disjoint bands whose parent length B ranges between (log N)^2 and sqrt(N). There are A>=c log N/s bands for large N in the parameters below. EVERY word has a band with average squared variation <=1/A. Mark blocks where that variation exceeds rho^2/16 bad; total bad length <=16N/(A rho^2). Every other block stays within rho B of its straight chord: Cauchy-Schwarz bounds the deviation at subblock boundaries by B sqrt(variance), and within a subblock at most 2B/2^s further deviation. This also controls the second coordinate since their total displacement is time.

## Weighted count
For fixed selected band record every B-block horizontal count, hence its endpoints; at most (B+1)^(N/B) profiles. Record bad blocks with at most 2^(N/B) patterns. Ignore full padded blocks and charge <=B bits for the single block containing the exit.
* Good almost-axis blocks (p<=eta or p>=1-eta): at most 2^(BH_2(eta)) words with that count, weight <=1.
* Good mixed blocks: by the hole estimate at most epsilon B active samples, so each path has weight <=2^(-(1-epsilon)B). Even using all 2^B words as a count, their weighted contribution is <=2^(epsilon B).
* Bad blocks: at most one bit per step.
Sum over selected bands and exit lengths (polynomial choices). Uniformly in start,
log_2 M_L <= N max(H_2(eta),epsilon) +16N/(A rho^2)+(N/B)log_2(2(B+1))+B+O(log N).
Use the allowed extrema of B to bound the varying terms.

Take eta=c epsilon/log(1/epsilon) with small absolute c so H_2(eta)<=epsilon. Then log(1/rho)=O(epsilon^-1 log^3(1/epsilon)). For epsilon=(log log N)^(-alpha), alpha<1, this is o(log log N); K^J and rho^-2 are (log N)^o(1). All spatial scales are legitimate since B>=(log N)^2, and 1/(A rho^2)=(log N)^(-1+o(1))=o(epsilon). The remaining profile and exit charges divided by N are o(epsilon). Taking epsilon=(log log log N)^4/(log log N) also gives log(1/rho)=o(log log N), establishing the sharper stated rate. All constants can be enlarged for small L.

Embed origin-expanding N-step reverse-coordinate paths in a single dyadic tile L>=N+1, L<2(N+1), and extend at the origin by one fixed exit edge; origin weight is 1. At debt <=delta N each contributes weight >=2^-deltaN, so all N+1 starting origins contribute at most (N+1)2^(delta N)M_L. This proves the origin-inclusive rate, and provides the same subexponential error to the fugacity pressure max(0,log(2t)) via t^z=2^-z(2t)^z for any fixed t>0. The matching entropy lower already follows from the axis-prefix construction. No height, actual prime or dominant-ancestor selection conclusion is asserted.

## Archive transfers
- [October dyadic Collatz energy via parity breaks](https://github.com/eliottcassidy2000/math/commit/58b8699d899225233dcf9263b22f556001066ac3) motivates the octave energy budget; the present identity is deterministic martingale orthogonality, not a claim about prime correlations.
- [Crossing partition transfer and second dyadic dimension](https://github.com/eliottcassidy2000/math/commit/2754a9519bb72107a5fa4815a86aa8fbac4f4339) suggests recording boundary endpoints before charging internal path choices separately.
- [October two-orbit Haar alignment and normalized debt](https://github.com/eliottcassidy2000/math/commit/9dc16269ce6c9b19c300e09102554db540e840ba) suggests choosing the scale using actual path data rather than pretending the dominant ancestor is uniform.
