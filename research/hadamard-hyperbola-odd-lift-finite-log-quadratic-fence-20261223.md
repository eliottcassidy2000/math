# Odd Frobenius lift exceptions: a finite-log fold and quadratic exclusion fence

Gauss's [universal dyadic plateau and odd lifting test](https://github.com/eliottcassidy2000/math/commit/4bfb363dcb3d2fc12a631dc82a899f33b4d506a9) leaves the odd exceptional primes as a cyclotomic polynomial divisibility question. Rewriting the polynomial BEFORE reducing it gives a substantially stronger automatic lift region: possible odd exceptions satisfy a QUADRATIC lower bound in p, rather than the previous linear degree bound.

Keep p>=5 odd prime, ℓ distinct odd prime, α_a=2+ζ^a+ζ^(−a)=(1+ζ^a)^2/ζ^a, and B the integral folded Dirichlet inverse in Gauss's theorem. Let d_ℓ be the residue matrix order, so the odd plateau exception means B^(d_ℓ)=I mod ℓ².

Define the alternating finite logarithm over F_ℓ,
 H_ℓ(X)=sum_(j=1)^(ℓ−1) (-1)^(j−1) X^j / j.
Then the exception is EXACTLY
 Φ_p(X) divides H_ℓ(X) mod ℓ.
Indeed in the unramified cyclotomic ring used by Gauss,
 α^ℓ−σ(α)=ζ^(−ℓ)[(1+ζ)^(2ℓ)−(1+ζ^ℓ)^2]
              ≡2ℓ ζ^(−ℓ)(1+ζ^ℓ) H_ℓ(ζ) mod ℓ²,
using binom(ℓ,j)/ℓ≡(-1)^(j−1)/j. The prefactor after ℓ is a unit since ℓ,p odd, ζ is primitive of order p, and 1+ζ^ℓ cannot vanish modℓ. Gauss's first-lift argument then says the minimum lift valuation is1 iff some cyclotomic root has H_ℓ nonzero. Checking all real reciprocal pairs is equivalent to all primitive roots, since inversion preserves the vanishing, either from α invariance or from H_ℓ(X)=X^ℓ H_ℓ(1/X). In particular ℓ<p is automatic by degree.

## Quadratic exclusion theorem

Write ℓ=kp+s with 1<=s<=p−1 when ℓ>p. If the plateau exception occurs, necessarily

 s−1 <= 2(k+1)−1[k+1 even],
 p−s <= 2k−1[k even].

Hence p−1<=4k+1 and k>=ceil((p−2)/4). In particular

 ℓ >= p·ceil((p−2)/4)+1

is necessary for odd exceptional lifting. This is only an exclusion fence, not a claim that primes above the fence are exceptional. It implies automatic ordinary ℓ-adic growth for all primes below the bound, by Gauss's order-lifting theorem.

Proof. Fold H_ℓ modulo X^p−1. Its coefficient A_r at each residue r=0,...,p−1 is the alternating reciprocal sum over j≡r modp. Since Φ_p=1+X+...+X^(p−1), divisibility is equivalent to ALL p folded coefficients being equal (the folded polynomial has degree<p). For 1<=r<=s−1 the coefficient is (-1)^(r−1) R_(k+1)(r), and for s<=r<=p−1 it is (-1)^(r−1) R_k(r), where
 R_d(x)=sum_(j=0)^(d−1) (-1)^j/(x+jp).
If a segment of L consecutive residues of the same d has constant A_r, then each of its L−1 adjacent pairs is a zero of R_d(x)+R_d(x+1). Its 2d poles are distinct over F_ℓ on every relevant segment: overlap between the two lists would require (j−i)p≡±1 modℓ with |j−i|<=d−1. For d=k the magnitude is <=(k−1)p<ℓ−1; for d=k+1 the segment is nonempty only if s>=2, giving kp<=ℓ−2. No pole overlap is possible and each pole has nonzero residue. The rational function is therefore nonzero and, clearing its denominator, has numerator degree at most 2d−1, at most 2d−2 if d is even (sum of alternating residues then vanishes). The adjacent pairs are not poles, and are distinct modulo ℓ. Thus L<=2d−1[d even]. Apply to the two segments of lengths s−1, p−s and add. Exactly one of k,k+1 is even, giving the theorem.

Small first strip improvement: all odd ℓ<2p are automatic for p>=5. When p<ℓ<2p, k=1; the necessary inequalities give s−1<=3 and p−s<=2. Adding yields p−1<=5, hence p<=6; this excludes every p>=7 in that strip. For p=5 only possible ℓ in (5,10) is7, s=2, p−s=3>2. More generally for ℓ=2p−1 the residue p−1 is represented once, coefficient 2 modℓ; residue1 has coefficient 1−2/3=1/3, not equal unless ℓ=5. So even that endpoint never gives an exception for p>=5. This explicit endpoint check also handles the first strip without a degree bound.

## Sharper subcases

* If ℓ≡1 modp then s=1 and k is even. The long segment requires p−1<=2k−1, hence k>=(p+1)/2 and ℓ>=p(p+1)/2+1 (plus k even).
* If the odd prime ℓ is base-2 Wieferich (2^(ℓ−1)=1 modℓ²), the exception forces ALL folded coefficients zero, not merely equal. Indeed H_ℓ(1)=(2^ℓ−2)/ℓ modℓ and equals p times the common coefficient, p invertible modℓ. Now each r in a same-length segment is a root of R_d itself. Its d distinct poles have nonzero residues and numerator degree <=d−1 minus one more for even d. Thus s−1<=k−1[k+1 even], p−s<=k−1−1[k even]; add to get p−1<=2k−2, so k>=(p+1)/2. This is a stronger joint base-2/cyclotomic fence, not a claim that one Wieferich condition implies the other. Note also H_ℓ'(X)=(1−X^(ℓ−1))/(1+X), so in the case ℓ≡1 modp every hypothetical cyclotomic zero is at least double; the folded-segment argument already improves that elementary multiplicity degree bound.

## Independent check
Direct modular reciprocal folding for all prime p from5 to101 and distinct odd prime ℓ≤3000 tested 10,272 pairs, including 3,072 below the quadratic fence. No exception occurred. This check is supplemental, not evidence substituted for the lower bound.

## Archive crosswalk

- [Nonlinear trisection versus Pisano iteration](https://github.com/eliottcassidy2000/math/commit/71d54bd8fc1150df722babf9250f7c039d99db98): the actual Frobenius iterand is (1+ζ)^2/ζ. Factoring it removes the artificial degree doubling from the Chebyshev chart.
- [Marked divisor board and hidden mixed directions](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/hidden-mixed-direction): the required zero is ALL p folded reciprocal sums equal, not just their single Jacobi/total read; a common constant is a real residual register, and the base-2 Wieferich condition kills precisely that constant.
- [Guarded Ferrers allocation](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/guarded-ternary-allocation): residues split into two exact carry-height segments. Alternating signs convert equality of adjacent folded registers into a rational numerator of degree O(k); comparing to the physical segment length produces the quadratic fence.

This is a conductor theorem for the supplied cyclotomic primitive vector. The unrestricted odd-prime lift (e.g. Wall–Sun–Sun type issues at p5) is not resolved, and no implication for Fermat primes, prime runs or absolute shtukas is claimed.
