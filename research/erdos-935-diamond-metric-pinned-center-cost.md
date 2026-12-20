# The exact price of pinning centers in the Erdős 935 distance-band metric

This complements the [interval rigidity result](https://github.com/eliottcassidy2000/math/blob/6a55efaaf47ffdf4dee46c5afedaee5d6db20a7f/research/erdos935-diamond-high-resolution-interval-rigidity.md). That result reduces the trimmed readout loss to a quadratic moment in the normalized metric coordinate. Here we isolate that quadratic problem. The formula is exact for finite \(M\) in the quadratic model, not for the original relative-entropy objective.

## Several pins, with an exact optimum

Put \(t_i=(i-\tfrac12)/M\). Let \(0\le c_1\le\cdots\le c_M\le1\) be the reported centers. Prescribe any subsequence of pairs \((t_i,c_i)\), adjoining \((0,0)\) and \((1,1)\). Write \((u_j,z_j)\) for this ordered list. Then the least quadratic loss on the uniform unit interval, allowing randomized assignments, is exactly
\[
 \frac{1}{12M^2}\sum_j\frac{(z_{j+1}-z_j)^3}{(u_{j+1}-u_j)^2}.
\]
The minimizing centers are obtained by piecewise-linear interpolation of the pins on the uniform midpoint grid. Assign each point to its nearest center (ties arbitrary). The reported centers here are reconstruction values, not constrained to be centroids of their assigned sets. The optimum is therefore a lower bound when centroids are required.

Indeed each point is cheapest at its nearest center. Integrating between adjacent centers gives a contribution \((c_{i+1}-c_i)^3/12\), and the end contributions are \(c_1^3/3\) and \((1-c_M)^3/3\). Equivalently, the normalized cost is the integral of the cubed slope of the piecewise-linear map through *all* the center pairs and the two endpoints. On each pinned segment, Jensen says the slope must be constant at minimum. This also handles coincident centers. The unconstrained midpoint grid is the usual [uniform-source quadratic quantizer](https://www.szit.bme.hu/~gya/publications/GyLi00.pdf#page=3).

For one pin at rank \(t\) and position \(c=t+\delta\), the exact relative excess is
\[
 \frac{c^3}{t^2}+\frac{(1-c)^3}{(1-t)^2}-1
 =\frac{3\delta^2}{t(1-t)}+
   \frac{(1-2t)\delta^3}{t^2(1-t)^2}.
\]
In particular it is at least \(2\delta^2/[t(1-t)]\), by using \(x^3-3x+2=(x-1)^2(x+2)\) for the two nonnegative slopes. Thus all centers are within \(\sqrt{\varepsilon/8}\) of their grid ranks at normalized excess at most \(\varepsilon\). The sharp leading uniform bound as \(\varepsilon\downarrow0\) is \((1+o(1))\sqrt{\varepsilon/12}\): outside \(t\in[1/5,4/5]\) the preceding lower bound already gives coefficient at least \(12.5\); inside, the cubic correction is \(O(|\delta|^3)\) uniformly. For odd \(M\), displacing the middle pin attains \(12\delta^2\) exactly. The other centers then stretch affinely on each side of that pin. A numerical check of the one-pin identity covered 52,275 triples \((M,i,c)\) for \(M\le50\) and \(c\in\{0,1/40,\ldots,1\}\).

## Removing mass before reading the pins

Let the trimmed label densities be \(g_i\ge0\) on \([0,1]\), with \(g=\sum_i g_i\le1\) and \(B=\int_0^1g>0\). Let \(D=\sum_i\int g_i(y)(y-c_i)^2\,dy\). The same pinned lower bound applies with a factor of \(B^3\) and with each pin position replaced by \(F(c_i)/B\), where \(F(c)=\int_0^c g\).

In fact \(F\) is 1-Lipschitz, so transporting both source points and centers by \(F\) cannot increase quadratic loss. The pushforward of \(g(y)dy\) is Lebesgue measure on \([0,B]\), by continuity of the cumulative integral (flat intervals carry zero source mass). The individual label pushforwards sum to that measure. Rescaling \([0,B]\) contributes one factor of \(B\) in mass and two in squared distance. Finally \(|F(c)/B-c|\le1-B\), since both \(F(c)\le c\) and \(F(c)\ge c-(1-B)\), with \(0\le F(c)/B\le1\). Consequently, if \(12M^2D/B^3\le1+\varepsilon\), the original ordered centers are each within \(1-B+\sqrt{\varepsilon/8}\) of their grid ranks, including when the deleted mass was spread over many small sets.

This gives a joint test for named center positions even after trimming. To use it at finite \(M\) for the diamond readout itself one still needs quantitative bounds for the retained mass and the error in replacing entropy by the quadratic moment. It does not prove a pointwise estimate for actual integer starts in Erdős 935.
