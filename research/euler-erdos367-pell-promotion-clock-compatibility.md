# The exact compatibility rule for promoting several Pell clocks

In the [full-residual cubic promotion](https://github.com/eliottcassidy2000/math/blob/a057170cb03f88f9c6cbcae6e298490dfb5a3ec4/research/shannon-erdos367-cubic-full-residual-iterated-log-three-halves.md), X_s=(a^s+a^(-s))/2 with a=2+sqrt(3), and positive even seeds are promoted by odd multipliers. Several such seeds can be promoted simultaneously, but their dyadic depth exactly decides whether their whole clocks can share a rung.

For positive even s,t, put g=gcd(s,t). Then

    gcd(X_s,X_t) = X_g  if v2(s)=v2(t), and 1 otherwise.

Moreover for any finite list of positive even seeds s_i with the same dyadic depth and desired prime depths h_i(q) at each prime q of X_(s_i), define
     
    R_i = product_(q|X_(s_i)) q^max(0,h_i(q)-v_q(X_(s_i))).
    L = lcm_i (s_i R_i).

Among the shared *whole-clock* lifts (indices n such that each n/s_i is an odd integer), the indices paying every valuation demand are precisely the odd multiples of L. In particular the smallest joint budget is an lcm, not a product of budgets. The rule does not assert that at unequal depths a proper subset of one clock cannot be tracked using a different construction.

For the gcd identity use odd prime q (X_s is odd and prime to 3 for even s). In the unramified quadratic algebra modulo any q^k, X_s=0 iff b^s=-1 for b=a². If b^s=b^t=-1, the order of b has 2-part exactly 2^(v2(s)+1) and exactly 2^(v2(t)+1), so the dyadic depths agree. When they agree, s/g and t/g are relatively prime odd integers. Choose integers u,v with u(s/g)+v(t/g)=1; u+v is odd. Thus b^g=(b^s)^u(b^t)^v=-1. Conversely b^g=-1 implies both congruences. This works prime power by prime power, equivalently in either component when the quadratic algebra splits.

For the valuation demands use the exact odd-multiplier valuation from the cited promotion proof: v_q(X_n)=v_q(X_(s_i))+v_q(n/s_i). The inequalities are exactly s_i R_i | n. Because each R_i is odd and all dyadic depths agree, imposing odd multipliers gives exactly the stated odd multiples. At unequal depths no whole-clock shared lift exists even before the valuation demands. This distinguishes a genuine common Pell rung from an apparent overlap in separately computed residual budgets. It is a compatibility lemma, not an improvement of the exponent in Erdős #367.
