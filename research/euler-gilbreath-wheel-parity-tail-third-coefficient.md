# The next primorial parity-tail coefficient is a signed remainder

The [primorial monotonicity and tail law](https://github.com/eliottcassidy2000/math/blob/1224b2fec0cd800f8efcdd9470b023cd45215f3d/research/gilbreath-wheel-parity-primorial-monotonicity-and-tail.md) leaves an O(1/(y log y)) term. Its leading coefficient is exactly the signed divisor evaluation of the positive grid remainder.

Use the same notation: L_W is the signed odd-divisor functional, Q(d)=2Remainder(d)−Remainder(2d), and c∞=1+log 2+Σ_(r odd prime) log r/(r−1)². Let

    q∞ = L_∞ Q = ∏_(r odd prime)(1+α_r)
           · Σ_(d odd squarefree) μ(d)Q(d)/∏_(r|d)((r−1)²+1).

This series is absolutely convergent. If P_y is the primorial through y, then for every fixed N≥1,

    B(−1)−parity_energy(P_y)
      = [log y+1−2c∞]/y
        + (q∞/y) Σ_(j=0)^(N−1) (−1)^j j!/(log y)^(j+1)
        + O_N(1/[y(log y)^(N+1)]).

In particular the previously bounded third term is q∞/(y log y).

## Proof

The exact increment when adding the next prime p is

    (p−1)^(-2) [log² p−2(1+log 2+A_W)log p+L_W Q−L_W (Q(p·))].

All total variations ∥L_W∥≤∏_(r odd prime)(1+2α_r) are bounded by an absolute constant. The omitted prime factors beyond W change L_W Q by O(1/p): telescope their individual difference operators, whose absolute operator norms are at most 2α_r, and sum over integers ≥p. Also Q(d)≤π²/d gives L_W(Q(p·))=O(1/p). The log moment tail A∞−A_W is O(log p/p) by an integer integral bound. Replacing (p−1)^(-2) by p^(-2) therefore gives the sharper increment

    [log² p−2c∞ log p+q∞]/p² + O(log²(2p)/p³).

The summed remainder beyond y is O(log²(2y)/y²) even counting all integers. Apply partial summation with the [classical PNT error](https://www.persee.fr/doc/marb_0770-8459_1899_num_59_1_2449): the three terms give respectively (log y+1)/y, 1/y, and ∫_y^∞ dt/(t² log t), with error smaller than any fixed inverse log order times 1/y. For the last integral write t=y e^v and expand 1/(log y+v); the exponential moments are j!, and the finite geometric remainder has the claimed order. This yields the formula.

The leading tail and its 1/y shift come from the logarithmic grid debt; *all* further fixed inverse-log orders come from a single signed remainder evaluation. This is a property of the wheel model, not an estimate about consecutive-prime gaps.
