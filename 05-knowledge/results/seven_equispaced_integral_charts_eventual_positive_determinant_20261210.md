# Seven equally spaced charts have exact positive determinant of order s^14
December 10, 2026. Extend the [six-chart nested minimizer](https://app.slack.com/archives/C0CR5PHT4LR/p1796887880803349) and [three-chart exact cost](three_four_integral_trace_charts_exact_positive_determinant_20261210.md) to the integral power-basis order with nodes \(0,s,\ldots,6s\). For all sufficiently large integer \(s\), the minimum determinant of a positive balanced form is
\[
 \boxed{(15s^4-1)^2(36s^6-9s^4-1)\sim8100s^{14}.}
\]
The unique eventual twist (also invariant under reflection of the nodes) is
\[
 g(x)=1+x(x-2s)(x-4s)(x-6s)\,[1+(x-s)(x-5s)].
\]
This is another nested minimizer, but the outer layer has four equal unit readings. No explicit spacing threshold is claimed.

## Force four equal readings

As in the previous determinant results, an integral positive balanced form is represented by an integral twist of degree at most six, with signs \(+,-,+,-,+,-,+\). Its determinant is the product of its seven absolute values. The displayed twist has values 1 at the even nodes, \(1-15s^4\) at the outer odd nodes, and \(1+9s^4(1-4s^2)\) at the middle odd node, so it gives the stated upper bound.

For a minimizing twist, at least one reading has absolute value 1: shifting the constant by an integer is permitted throughout the interval of constant shifts that preserve all signs. Strict concavity of the logarithm of the product forces a minimum at an endpoint of that interval, where a reading is a signed unit.

The largest reading is \(\gg s^6\) by its positive integral leading coefficient and interpolation at the scaled nodes. Delete that node and reduce the twist modulo the monic polynomial of the six others. Removing one reading leaves at least four sign changes, so this integral remainder has degree at least four. Its leading coefficient is a nonzero integer; interpolation of that coefficient on the rescaled fixed six-node set shows that the second-largest reading is \(\gg s^4\). All constants here are absolute, since only seven choices of removed node are possible. Thus, for any minimizer, the product of its five smallest magnitudes is \(O(s^4)\).

Suppose only one of those five has magnitude \(<s/2\). It is the signed unit, and the other four are all \(\gg s\) and \(O(s)\), by their product bound. In fact the five small readings then lie **exactly** on an affine line. To see this, take the signed-unit node \(i_0s\). For each other small node \(is\), the integer
\[
 d_i=(g(is)-g(i_0s))/s
\]
is bounded and is congruent to \((i-i_0)g'(0)\bmod s\), by expanding the integral polynomial. For any two such nodes the bounded integer \((j-i_0)d_i-(i-i_0)d_j\) is divisible by \(s\), and hence zero at large spacings. This gives an exact affine line with bounded rational slope and denominator at most 6. Multiply by its denominator, subtract it from the twist, and divide by the monic product of the five corresponding linear factors. At either large node the resulting pre-division difference is nonzero (the line is only \(O(s)\)) and divisible by \(s^5\). Hence both large magnitudes are \(\gg s^5\); the largest was already \(\gg s^6\). With four additional magnitudes \(\gg s\) this costs \(\gg s^{15}\), impossible.

There are therefore at least two readings \(<s/2\) in magnitude. Their signed values agree modulo \(s\), as do all readings, so they equal the signed unit exactly. If exactly \(j=2\) or 3 readings have that same value, subtract it and divide by the monic product of their \(j\) factors. Every other magnitude is then \(\gg s^j\), from its nonzero difference from the signed unit. The largest two still cost \(\gg s^{10}\), and the other nonunit readings cost at least \(s^{j(5-j)}\). For \(j=2,3\) the total is \(\gg s^{16}\). Thus at least four readings equal the unit. Only the positive sign class has four nodes, forcing all four even-node readings to be 1.

## Residual three-chart minimization

Write \(g=1+x(x-2s)(x-4s)(x-6s)H(x)\), \(H\) an integral quadratic. At \(s,3s,5s\), its signs are \(+,-,+\). Each odd-node magnitude of \(g\) is comparable to \(s^4\) times the corresponding magnitude of \(H\); the determinant upper bound therefore gives a product \(O(s^2)\) for the three residual magnitudes. Their largest is \(\gg s^2\) by the quadratic leading-coefficient relation, so the other two are bounded. All three signed residual values agree modulo \(2s\); the bounded two must then be the positive endpoints, with common value \(u\ge1\). Consequently \(H(x)=u+h(x-s)(x-5s)\) for a positive integer \(h\). The determinant becomes
\[
 (15s^4u-1)^2(36h s^6-9s^4u-1).
\]
Here \(u,h\) are bounded on the competing product scale, and the leading constant is \(8100u^2h\). The unique minimum integer choice is \(u=h=1\), and its strict leading separation yields the eventual exact formula.

This is an integral interpolation result. The use of one exact affine subtraction is important: bounding the magnitude of each small reading separately would not rule out the competing single-unit regime.
