# The dyadic transition interval has the same carry Smith law

The [arbitrary-truncation carry theorem](https://github.com/eliottcassidy2000/math/blob/d057a5a623a6968886421f40908e8c1f9eafb429/research/absolute-shtuka-frobenius-carry-arbitrary-truncation-smith.md) gave the explicit two-length formula for all N>=p^a−1 at odd primes but left a dyadic interval. Here the same formula is proved for **all primes and every N>=p^a−1**, including 2^a−1<=N<3*2^(a−1)−1 at p=2. Only one composition of residue ideals needs to be checked; the entire shear need not be changed.

Retain its notation. At the top dyadic layer write u=2^(a−1), so e=u, m=u−1 and N=m+ku+rho. From the previous proof the only unsolved case is k=1 and 2<=rho<u/2; all others either have J' containing 2O or have at least three lower digits to spare. In the remaining case N=2u−1+rho. The lower chart B=S_(a−1) has minimum Smith exponent 3 by the previous theorem, so h_B=X^N/2 is divisible by 4. Put g=h_B/4=X^N/8. Its image in S_(a−2) is itself divisible by 2 since the minimum exponent of X^N on S_(a−2) is at least 7. Thus, on the common quotient D=B/2B=F_2[X]/X^(u−1), the class of g lies in the ideal of X^(u/2−1); this is precisely the kernel of projection to the smaller chart mod 2.

In the top Eisenstein chart h_O has theta-valuation u−1+rho, so 4o/h_O, for any integral o, has valuation at least u+1−rho. Its residue in D lies in the ideal of X^(u+1−rho). An integral linear lift ell:O→B respecting the common residue quotient preserves that ideal modulo two. Therefore

    h_B ell(o/h_O) = g ell(4o/h_O) ≡ 0 mod 2B,

since the two displayed powers add to 3u/2−rho > u−1. That is the only missing integrality property of the original shear. The splitting of the remaining fiber product works as before, since 2h_B B⊂8B and O/J' is killed by 4. The top layer contributes u−rho copies of 1 and rho copies of 2; the lower list rises by one. This closes the interval. It is the product of the two **marked kernels** that vanishes, not either factor by itself.

As an independent check, exact modular Smith elimination on the companion matrix agreed for all 30 transition lengths with a=2,3,4,5. At a=4,N=17 the list is six 1s, two 2s, two 4s, two 5s, two 10s and one 20. The free constant can be restored as before for the original overlap. This is still local integral arithmetic, not an absolute-shtuka descent theorem.
