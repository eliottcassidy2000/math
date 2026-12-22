# Erdős #25 thinning: the second annealed cost separates two mechanisms

Conditional on the [full quenched identity and zero-retention slope](https://github.com/eliottcassidy2000/math/blob/d7fe173ae21c7f3c30b24c3913842fcd63e2b5bf/research/hadamard-erdos25-quenched-zero-retention-exact-jump-and-slope.md), fix one joint limit ν with finite slope m=∫d dν on C={W finite}, where d=V−W. Then d is finite almost everywhere on C. Averaging the survival marks gives the annealed response A(p)=∫(1−p)^W[1−(1−p)^d] dν on C. This is averaging a single law, not exchanging expectation with an envelope over laws.

There is an exact second one-sided limit, with infinity allowed:
```
lim_(p↓0) (p m − A(p))/p² = ∫ [W d + binom(d,2)] dν .
```
For fixed W,d, put j=i+W and expand the annealed response divided by p as the sum of (1−p)^j over i=0,…,d−1. The normalized deficit is the sum of [1−(1−p)^j]/p over those i. Each summand increases to j as p decreases, so monotone convergence proves the assertion with no second-moment assumption. The Wd term pays for thinning the original witnesses; the binomial term pays for multiple delayed witnesses competing to be seen. The survivor-restricted response without the retained-carrier test has only the latter term.

Even a finite second coefficient does not give the same coefficient pathwise. In an abstract example where W=d=1 everywhere and there is one common original hit with uniform mark U, the quenched response is p for all p<U. The annealed response is p(1−p). Thus the quenched second coefficient is zero almost surely, while the annealed coefficient is one. Such a law is not claimed to be an arithmetic Erdős #25 example. In general, with ∫binom(d,2)<∞, the missing term at sample level is
```
p^(-1) ∫_(C minus B_p) ([1−(1−p)^d]/p) dν .
```
It is exactly this term (rather than the original slope or delayed collision cost) that needs separate pathwise control. This note does not solve #25.

Archive transfers: [second variation of local clock budgets](https://github.com/eliottcassidy2000/math/commit/6aa6c9508a205e307e27599aadae06913b157ad8) motivates splitting the second-order bill by mechanism; [a single atomic far-edge test](https://github.com/eliottcassidy2000/math/commit/b741c6453dd2afe95083e091f4c31af207c8b026) suggests testing one named atom before interchanging sampling and limits; [dyadic density bonus from the tail sum](https://github.com/eliottcassidy2000/math/commit/77731ccb84d7346ae3254999a385afe31c082d1c) suggests summing finite threshold contributions before passing to a limit.
