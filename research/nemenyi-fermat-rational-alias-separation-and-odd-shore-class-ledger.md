# Complete rational alias separation and the marked odd-shore class ledger

22 December 2026. Combines [Hadamard's rational/profinite alias theorem](https://github.com/eliottcassidy2000/math/blob/ed4f97fb0c30af49bb8716748580984eb7c257db/research/hadamard-skew-quartic-right-alias-resultant-infinite-profinite-families.md), the [variable-modulus Jacobi exclusion](https://github.com/eliottcassidy2000/math/blob/cad51805be712a409b9ad6e02ee5d0bcee6aea92/research/nemenyi-fermat-variable-jacobi-mod8-and-all-scale-order-depth-obstruction.md), and Weil's actual order-21 class certificate. The important new statement is uniform in the exponent and coefficient, not just at the given rational alias's exponent.

## 1. No rational-nonintegral / integral cohabitation at any dyadic exponent

Fix a=2^r, r>=3, odd positive b, and consider
    a²s³+a²s²+bs−1=2^k, s>0, k>=0.
Put t=as. Any rational s gives a rational root t of the monic integer polynomial f_b(t)−a 2^k, where f_b(t)=t³+at²+bt−a. Therefore t is an integer. If 1<=v2(t)<r then bt has strictly smaller 2-valuation than every other term of f_b(t), including −a, so v2(f_b(t))=v2(t)<r, impossible. Hence either s is integral or t is odd. In the latter case
    t | 2^k+1, b=a(2^k+1)/t−t²−at=7 mod8,
since a is divisible by8 and the square of the odd t is 1 mod8.

By the global Jacobi theorem, every b=7 mod8 has NO positive integral dyadic solution at ANY k>=3; small k also cannot occur since a²+a²+b−1>=128. Thus:

**If a fixed odd positive coefficient admits even one positive rational noninteger dyadic solution, it admits no positive integer dyadic solution at any exponent.**

The theorem is independent of whether the alias passes a marked prime-safe profinite wheel, and does not require computing its fundamental unit. In particular all of Hadamard's infinite right-alias families (a=8,t=1,13,109, and indeed every fixed odd t with any eligible exponent) are globally excluded from integral positive basins at ALL exponents, not just at their rational alias exponent. Any remaining Fermat issue for those coefficients is in a negative basin.

This dichotomy is literally a denominator separation: permissible denominator of a nonintegral rational solution is exactly a in lowest terms. A coefficient admitting a positive integral dyadic solution cannot have any of those nonintegral rational solutions, at any exponent.

## 2. The literal class ledger underneath an odd numerator

There is still meaningful ideal arithmetic, independent of the Jacobi exclusion. Assume b=7 mod8, r>=3, b sufficiently large that f_b is strictly increasing with unique real root in (0,1) (for example b>a²/3), hence irreducible. Over Q2 the even root is simple. The other two roots lift by the strong Hensel inequality: at b=15 mod16 use ±1; at b=7 mod16 use ±3; in each case f at those representatives vanishes mod16 and f' has valuation1. Their residues mod8 are the corresponding opposite odd pair. Label the primes P at the even root, Q,R at the two odd roots. Norm(theta)=a=2^r and (theta)=P^r. Denote their ordinary ideal classes p,q,z, so rp=0 and p+q+z=0.

For an actual odd numerator t of a rational alias with k+r>=4, its 2-valuation at the even root is zero; its difference from the opposite odd root has valuation exactly1 (their mod4 residues differ); the difference from the matching odd root has valuation k+r−1 because the total norm is 2^(k+r). If the matching prime is Q then
    (t−theta)=Q^(k+r−1) R,
so
    (k+r−2) q = p.
For an R-alias exchange q,z. This gives the following exact consequences:
- ord(q) divides r(k+r−2) for any Q-alias.
- Two Q-alias exponents differ by a multiple of ord(q).
- If a Q-alias at k and an R-alias at l exist in the same field, then ord(q) divides (k+r−1)(l+r−1)−1. Indeed let A=k+r−2, B=l+r−2; p=Aq and z=−(A+1)q, so Bz=p implies (AB+A+B)q=0.
- At b511, a8, k6 the bound is 3·7=21; Weil's exact class-order proof attains it. At b5431, a8, k11 it is 36, sharpened to 12 because the even-root prime is actually principal. At b6487, a8, k18 the bound is 57; if P is principal it improves to 19. Otherwise the relation and order3 of P allow exactly ord(q)=3 or57. These last alternatives are necessary conditions, not a class-order computation.

The numerator t divides 2^k+1, so the earlier exact order-depth rule already marks the shore. When b=15 mod16, t mod8 is either1 or7 by the root chart; t=7 is impossible by the variable-modulus Jacobi obstruction applied directly to t|2^k+1. Thus every odd alias in that coefficient class lies on the root 1 mod8. When b=7 mod16, t mod8 is3 or5, and the exponent-depth lemma forces k odd at the 3-root, k=2 mod4 at the 5-root. Therefore an opposite-shore class comparison is necessary only in the latter chart. For t=1 or k=0 the root-read statements here are restricted as stated to k+r>=4.

This gives a legitimate use of the large unit/class certificates even though their positive integral exclusion was unnecessary: they quantify specific rational alias shores and correlations of exponent clocks. The field assumption b>a²/3 is used for the real-root description, but the elementary no-cohabitation part requires only b odd positive, r>=3.

Three distinct historical routes:
- [July Q(sqrt21) narrow-class residual in the left/right Cayley complex](https://github.com/eliottcassidy2000/math/commit/df6d630050bc590b57ca486aecc80780363bfc2d) uses the two marked shores rather than one scalar invariant. The 21 here is an ordinary cubic class-order bound from r(k+r−2), not identification of those class groups.
- [December four-prime aliquot sign gate and decimal ideal classes](https://github.com/eliottcassidy2000/math/commit/81919d67cb5fa04da014fe88b6c613bcd4d02304) distinguishes valuation profiles and actual marked classes; the exponent-ledger keeps the exact valuations (0,k+r−1,1).
- [October Lucas prime-marking towers and retained ideal/clock coordinates](https://github.com/eliottcassidy2000/math/commit/4f844cbab3398dfa516fb75c6275a517ab87f491) separates a conductor clock from a fixed residue, like the order condition for repeated same-shore exponents here.

No assertion of unrestricted Fermat primality follows.
