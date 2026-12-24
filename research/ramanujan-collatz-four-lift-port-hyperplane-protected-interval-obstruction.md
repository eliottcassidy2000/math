# Rounded Fourier four-lift loss: the exact j=1 port hyperplane and a protected interval obstruction

2026-12-24. Extends the [lazy exponent energy inequality](https://github.com/eliottcassidy2000/each-problem/commit/772b8c3264a857a15883a66798208aae95187401) and the [abstract sharpness barrier](https://github.com/eliottcassidy2000/each-problem/commit/1b9a97b3b5bec668b2bc589b31be31747bccf94b). The question is whether retaining just the relation of the two ordinary j=1 parity-pair cylinders makes the discarded digit energy uniformly positive on an interval of slope exponents. It does not, although it gives an exact phase-sensitive local obstruction.

## 1. The port constraint

At depth h>=2 write M=4^(h-1), k_l=k0+Ml for l=0,1,2,3. The ordinary map T²(4u+v)=3^j u+b_v has j=(0,1,1,2), b=(0,1,2,8). As in the four-lift Parseval proof,

    R_l = rhat_h(k_l) = (1/4) sum_v A_v exp(-2pi i lv/4)
    A_v=exp(2pi i (k'_v b_v/M-k0 v/(4M))) rhat_(h-1)(k'_v)
    k'_v=3^(-j(v))k0 mod M.

The two j=1 terms use the exact same parent amplitude with a known relative phase. Thus with k'=3^-1 k0 mod M,

    A_2=exp(i delta) A_1,
    delta=2pi(4k'-k0)/(4M).

Inverting the four-point transform gives the hyperplane

    sum_l c_l R_l=0,
    c_l=exp(i pi l)-exp(i delta)exp(i pi l/2).

Exactly sum_l |c_l|²=8. In particular for any selected lift L,

    |R_L|² <= (1-|c_L|²/8) sum_l |R_l|².

This is sharp under this hyperplane alone: project the Lth coordinate vector orthogonally onto the hyperplane and normalize it (unless that projection is zero).

## 2. Local digit loss

Let f(u)=|1+exp(2pi i u)+exp(4pi i u)|²/9, and weights w_l=f(k_l q/(3*4M)) interpreted using the modular inverse of 3. Take L a largest weight and w_2nd the largest of the other three. The exact hyperplane bound implies

    sum_l (1-w_l)|R_l|²
      >= [1-w_L+(w_L-w_2nd)|c_L|²/8] sum_l |R_l|².

When w_L is high and its port phase mismatches, this is a genuine local loss of a named part of the energy. It sharpens just replacing the four-port quadratic form by its largest eigenvalue. It is a lower bound, not generally the exact constrained eigenvalue.

## 3. Why local constraints alone do not kill the protected interval

For h>=5 choose k0=3^h<M, so k'=3^(h-1) and delta=2pi*3^(h-1)/4^h. Let q=3^d modulo 4^h with |d|<=C sqrt(h), for any fixed C. For sufficiently large h the exponent h+d-1 is nonnegative, and the l=0 multiplier phase is exactly

    theta=3^(h+d-1)/4^h=(3/4)^h * 3^(d-1).

Both |delta| and |theta| tend to zero exponentially, uniformly throughout the protected interval of d. The l=0 weight approaches one; and |c_0|²=|1-exp(i delta)|²=O(delta²). Moreover the normalized projection of the coordinate vector e_0 onto the port hyperplane is the SAME vector for all these q (the hyperplane depends on k0,h but not q). For that admissible vector of squared norm one,

    sum_l w_l |R_l|² >= f(theta) (1-|c_0|²/8)
       = 1-O_C((3/4)^(2h)*3^(2C sqrt(h))).

Thus even a common local lift vector can have exponentially small loss throughout an exponent interval of diffusive width. The exact relation between the j=1 ports does not, by itself, preclude the protected-interval sharpness model. In the real Collatz Fourier system the parent amplitudes A_0,A_1,A_3 cannot be chosen independently at every frequency or every depth. They are linked by the ordinary parity map's recurrence, arithmetic real phases and Parseval mass. The possible mechanism to force summable damping must use those simultaneous constraints; the local hyperplane test cannot establish it.

This is only an obstruction to a proof route. The exhibited vector is an abstract local amplitude, not the actual rhat_h vector. It neither establishes physical large energy nor rules out faster actual decay.

Archive connections: [persistent primitive resonance](https://github.com/eliottcassidy2000/each-problem/commit/555c8efab23fb93e9d147b3707ce79bd8be4a9ec), [quadratic parity Fourier triangle](https://github.com/eliottcassidy2000/each-problem/commit/f48947a1974cb6df9d231b285d84544808093e9e), [fiber zipper](https://github.com/eliottcassidy2000/math/commit/c315b73a24231a892891e63c46d1f08c59452384), [finite-corrector obstruction](https://github.com/eliottcassidy2000/math/commit/06b7dbf1f1b54dc81692b59f843e31d52da62bb8). The named local relation preserves one phase but does not reconstruct the parent register. The physical entrance and Collatz conjecture remain open.
