# Two independently marked residual clocks give a balanced cubic logarithmic gain

For the same actual consecutive pairs as the [asymmetric Pell two-site construction](https://github.com/eliottcassidy2000/math/blob/1c68e172e1ccd90d89ae02384519b9c7b82e5940/research/heraclitus-erdos367-asymmetric-pell-cubic-two-site-log-gain.md), there are infinitely many N for which **each** of B₃(N) and B₃(N+1) is at least a constant times N^(3/4) sqrt(log N). More generally any split of the logarithmic gain between the sites is possible. One can put arbitrarily many distinct fixed primes at prescribed exact sufficiently large valuations on either residual side. This does not increase the log exponent of the product or settle the upper bound in [Erdős #367](https://github.com/google-deepmind/formal-conjectures/blob/052e41081fc7cd924311c33dbde51b56b2d6dd40/FormalConjectures/ErdosProblems/367.lean).

Write a=2+sqrt(3) and a^t=X_t+Y_t sqrt(3). The pinned Pell construction proves N=4Y_t³X_(t−1) and N+1=V_t³W_(t+1), where V_t=(a^t+a^(1−t))/(a+1) and W_t=(a^t−a^(1−t))/(a−1). Each cube base is of order N^(1/4). The earlier gain put a single fixed prime on the first residual term. The second site can be enriched independently, and there is a supply of new, mutually compatible clock periods on both sides.

## Two sources of new periods

Take an odd prime l≥5, with l≠7 for the first source.

* First site: X_(2l)/7 is a positive integer greater than one. In fact X_(2l)=T_l(X_2)=T_l(7), with T_l the Chebyshev polynomial; the linear coefficient is ±l, so the quotient is prime to 7. It is also prime to 2 and 3: X_(2l) is odd by the recurrence, and X_(2l)≡1 mod 3 by reducing the scalar part of a^(2l). Any prime q dividing the quotient therefore has q≥5 and q≠7. In the quadratic field or the split quadratic algebra modulo q, a^(4l)=−1; its order is 8 or 8l. Order 8 implies q divides X_2=7, so the order is 8l. The first factor is marked exactly at t≡1+2l mod 4l.
* Second site: W_((l+1)/2)=Σ_{j=−(l−1)/2}^{(l−1)/2} a^j is also a positive integer greater than one, odd by the recurrence and nonzero mod 3 by setting a≡−1 in the scalar part. For any prime q dividing it, a has order l (a−1 has norm −2 so order one is impossible). The second term W_(t+1) is marked exactly when 2t+1≡0 mod l.

In both sources the order divides q−1 or q+1, since conjugation inverts a. Thus q≠l and q≥l−1. To get any finite list of clocks, choose each fresh l bigger than all previous l and q plus one, and use either source as desired. The l and q in different clocks cannot coincide. First-site clocks only overlap in their power of two; all accept t≡3 mod 4. The second-site clocks have odd length. The period requirements are therefore compatible.

## Exact depths and the cost of simultaneous lifting

For a selected q with indicated order d, let w_q=v_q(a^d−1), measured in the unramified quadratic algebra over Z_q (minimum of the two coefficient valuations). This is finite, ≥1 and the same on both conjugate split components when split, since a is a norm-one unit. On the marked class, the ordinary odd-q lifting-the-exponent identity (expand a^d=1+q^w u with unit u) gives

    v_q(X_(t−1)) = w_q + v_q(t−1)         on a first-site clock,
    v_q(W_(t+1)) = w_q + v_q(2t+1)        on a second-site clock.

For the first identity, multiply X_(t−1) by the unit 2a^(t−1), then compare a^(2(t−1))+1 with a^(4(t−1))−1; the other factor is a unit, and d divides 4(t−1). For the second, multiply by the unit a^t(a−1). The first-site prime cannot divide Y_t because t≡1 mod l excludes a^(2t)=1. The second-site prime cannot divide V_t because its odd order excludes a^(2t−1)=−1. Thus all these residual gains multiply, rather than double-count, the already marked cubes.

Prescribe any exact depths A_q≥max(w_q,3). At the first site require t−1≡q^(A_q−w_q) modulo q^(A_q−w_q+1); at the second do the same for 2t+1. The periods and the q-power constraints are pairwise compatible by the previous paragraph. Least positive CRT representatives give t=O(∏ q^A_q), with constant depending only on the fixed list. The two-site gain is therefore at least a constant times log N when measured as a product.

For a balanced gain, fix one prime on each side. Choose their powers respectively comparable to L^θ and L^(1−θ) for any fixed 0<θ<1. Then log N=O(t)=O(L); the two cube bases give B₃(N) ≫ N^(3/4)(log N)^θ and B₃(N+1) ≫ N^(3/4)(log N)^(1−θ). An exact valuation tending to infinity implies these CRT-selected indices are unbounded. Endpoint versions use a single clock or a fixed depth at the other site.

## Checked example

Choose l=5 on the first rail and l=7 on the second. Their residual primes are 37441 (order 40) and 71 (order 7), respectively; both have w=1. The phase merges to t≡31 mod 140. With t=438559723240608609531 both selected valuations are exactly 3. In (Z/q⁴)[sqrt(3)], direct squaring gives the scalar residue X_(t−1)=589573667144940193 at q=37441, divisible by q³ but not q⁴. At q=71, a^(2t+1)=(1,5726576) in the coefficient pair, likewise divisible at depth three after subtracting 1. These verifications need only repeated squaring in the displayed finite rings, not the enormous Pell integers themselves.
