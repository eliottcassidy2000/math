# Exact weighted distance of a merged delay bank

Extend the [equal-cost jet test](https://github.com/eliottcassidy2000/math/blob/2ac73f23334afe6362b8bd93bcb22ad48f6fdd2a/research/fermat-delay-row-lattice-and-equal-cost-jet-test.md) and the [period-distance bound](https://github.com/eliottcassidy2000/math/blob/857ecbb7ea1dcdbe2a53d65e8af6cc66961b62e4/research/fermat-delay-bank-noisy-period-distance-and-budget_20261215.md) to arbitrary multiplicities or *fixed* reserved slots. No increase in common precision is required.

## What distance is being decoded?

Take s distinct integral clocks all reducing to the same nonzero residue over F_p; let R=p^k≥s. The independent target is the s consecutive row observables, modulo p^B. In the integral polynomial quotient by the monic clock polynomial, these rows are the standard basis. Modulo p, Taylor expansion at the common residue gives the code spanned by binomial(t,j), 0≤j<s, evaluated at the selected delays t modulo R. The factor coming from the common nonzero residue is a coordinatewise unit. Let w_t count physical reads in residue t, allowing zero. The Hamming distance of the full row-observable code modulo p^B equals the **minimum weighted support of a nonzero Pascal word**, even if the minimum is zero. Indeed, a difference has some first nonzero digit in the target basis; its residue word forces unequal reads wherever nonzero. Conversely a target difference concentrated in the top digit realizes exactly that support. For actual Z_p monomial inputs the same necessity holds if B exceeds the largest Smith exponent: the top-digit target difference then lifts to an integral input. This is full row-observable recovery, not a necessary budget for recovering only the first input digit or a shared-parent curve. The weighted distance must exceed 2f+e for f corrupt replies and e flagged erasures.

## Exact recurrence

Write R=pQ and s=aQ+b with 0≤b<Q. Group weights into fibers w_(u+hQ), 0≤u<Q, 0≤h<p. Let W_j(u) be the sum of the j cheapest weights in fiber u. Write d(R,s;w) for the minimum weighted support, with d(R,0;w)=infinity and d(1,1;w)=w_0. Then

    d(R,s;w) = min(
       min_u W_(p-a+1)(u)     if a>0,
       d(Q,b;W_(p-a))        if b>0
    ).

An absent term is infinity. In particular, this computes the exact effect of a proposed addition, deletion, or redistribution of reports without enumerating p^s words. The depth is at most k and each level groups and sorts the fibers of its input, so the time is O(R log p) for a dense weight array.

**Proof.** Write a delay t=u+hQ. Lucas's identity sends binomial(t,jQ+i) to binomial(h,j)binomial(u,i). The coefficients of each of the top-digit basis terms j<a are therefore arbitrary functions of u: the full Q-by-Q Pascal matrix is unit triangular. The coefficient of term j=a, when present, lies in the smaller code of dimension b on u. If that last coefficient is zero, choose one nonzero fiber polynomial of degree at most a−1: it has at least p−a+1 nonzeros, and can vanish exactly on the a−1 dearest coordinates by choosing its linear factors there. If the last coefficient is nonzero on a fiber, the polynomial has degree exactly a and fixed leading coefficient, but its lower coefficients are entirely free. Choose roots exactly at the a dearest coordinates; rescale to the designated leading coefficient. The cost on that fiber is exactly W_(p−a)(u). Zero fibers need incur no cost. Minimize over the nonzero lower-digit coefficient word. These two alternatives exhaust the code. Uniform weights recover the ordinary digit-product distance.

## A tight budget not given by averaging the period

If s=R−1 and R≥3, the residue code is exactly the single-parity-check code sum_t y_t=0, before reinstating row unit factors. Indeed for j<R−1 some base-p digit j_i<p−1; the sum over that digit of binomial(h,j_i) is binomial(p,j_i+1)=0 mod p. Dimension gives equality. Every pair of classes is a possible support, so the distance is the sum of the two lightest weights. To enforce distance D≥1:

- If D=2h, the unique minimal profile up to permutation has h on every class, total Rh.
- If D=2h+1, take h on one class and h+1 everywhere else, total R(h+1)−1.

For the lower bound, write m for the least weight. If m≤floor(D/2), all R−1 other weights are ≥D−m, giving m+(R−1)(D−m), minimized on that range at floor(D/2). Otherwise all weights are ≥floor(D/2)+1. The formulas follow for R≥3. Thus the binary four-slot, three-clock bank needs exactly **seven** reads to correct one wrong report, with slots (1,2,2,2). Averaging a weight-two word gives only six. Distinct nonnegative delays realizing every multiplicity profile exist by adding multiples of R.

The recurrence matched enumeration of all nonzero words in 312 weighted cases (p=2, R=2,4,8 and p=3, R=3,9, all s, 12 profiles each, weights 0–5). The proof does not depend on that sample.
