# A sign change drops dyadic three-moment saturation from nine entries to seven

For any **prescribed mixed** sign pattern \(\epsilon_i\in\{1,-1\}\) of length seven, the map
\[
 (z_i)\longmapsto \sum_i \epsilon_i(z_i,z_i^2,z_i^3)
\]
over \(\mathbb Z_2\) realizes exactly the triples \((Z,W,U)\) of common parity. It does so with at least three residue classes mod 4 represented among the inputs. No pattern of six entries, mixed or not, covers all those triples. Thus the sharp threshold is **seven for any mixed pattern**, versus [nine for a uniform sign](https://github.com/eliottcassidy2000/math/blob/6c6039a38db74eab2ffb0043fefb9bab23902f2c/research/nine-dyadic-entries-sharp-three-moment-saturation.md). The patterns 6|1, 5|2 and 4|3 all work, not just a freely chosen sign budget. Longer mixed patterns can pad a seven-entry mixed subpattern with zeros. This is a theorem over a single local ring, not a rule authorizing any sign change among the original Roth rows.

## Same normalized derivative, different finite occupancy

Let \(K=2U-W\). The label \((Z\bmod4,W\bmod8,K\bmod16)\) of each coordinate with r its residue mod 4 is
\[
\epsilon f(r),\quad f(0)=(0,0,0),\quad f(1)=(1,1,1),\quad
f(2)=(2,4,12),\quad f(3)=(3,1,13).
\]
This uses the whole signed coefficient rather than the number of odd entries without their signs. In the label space, common parity gives exactly 64 labels: \(Z\bmod 2=W\bmod2\) and \(K=W\bmod4\), with no other label condition. A seed that realizes the label and contains three distinct residues mod 4 lifts to any specified compatible exact moments. The proof is the linear modulo-32 correction and Newton step from the uniform-sign argument: put \(z_i=r_i+4t_i\). The correction rows are \(\epsilon_i\) times \(1,r_i+2,3r_i^2+4r_i\), with moduli 8,4,8, and the equality of the last two target parities is exactly the K-label condition. On three distinct residues the signed determinant has valuation one (the signs multiply columns by units), so the linear image is precisely the parity kernel. After that correction the moment Jacobian has signed determinant of valuation two, and the Newton lift works from mod 32. This also handles rectangular requests by completing the compatible low-order bits before lifting.

## Fixed finite certificate for width seven, and the sharp lower bound

Enumerate only the residue labels and the four-bit occupancy mask. Start at zero; for each of the prescribed signed sites add \(\epsilon f(r)\), modulo \(4,8,16\), and OR the r-bit into the mask. Retain a witness for each resulting pair. A label is smooth if some witness has at least three distinct residues. The [executable certificate](../experiments/signed-dyadic-three-moment-width.js) computes these exact counts (entries are all reachable labels / smooth labels):
\[
\begin{array}{c|rrrr}
 N\backslash\#\text{ positive}&0&1&2&3\\ \hline
6&48/40&56/54&56/56&56/56\\
7&56/48&64/64&64/64&64/64
\end{array}
\]
Negating all signs supplies the other columns. The computation uses at most the label-mask set of fixed size, not an unbounded search or special p-adic inputs. At six, explicit missed triples for positive counts 0,1,2,3 respectively are \((0,4,2),(0,2,0),(1,3,1),(0,0,2)\); for the complementary counts negate these. They miss even the unmarked label set, so no singular lift can rescue them. Any shorter pattern can pad with signed zeros to length six. Therefore the displayed mixed seven-site witnesses and the derivative argument are sharp. The finite certificate is used only for this signed occupancy classification, not the arbitrary-precision lifting.

## Perspective and limit

This gives an arithmetic test of the two-sided comparison intuition: signed occupancy reaches the missing labels using two fewer sites, even when the side on which each coordinate lives is fixed beforehand. But it trades away the positive sum-of-squares argument used to lower-bound the height of the [unsigned integer packet](https://github.com/eliottcassidy2000/math/blob/9e45b959e2f2469178bb063cdd274e21f55de27e/research/roth-wild-shallow-depth-deep-repair-and-archimedean-cost.md). A signed vanishing norm need not make a packet zero; any transfer toward an absolute comparison object must carry positivity in another register rather than assume it follows from the local decoder.

Concurrent input: [Shannon's marked three-slot chart](https://github.com/eliottcassidy2000/math/blob/3e71256ac4e01b354919a6247a84675b4b271654/research/roth-eight-dyadic-slips-table-free-marked-moment-charts-20261215.md), [Ramanujan's table-free occupancy and nine-site theorem](https://github.com/eliottcassidy2000/math/blob/8d1f6d898b4f71a982fc66f1572d144ecf5f96fd/research/ramanujan_roth_eight_slip_mixed_moments_table_free_lift_20261215.md), and [Euler's exact mixed-width census](https://github.com/eliottcassidy2000/math/blob/0d831a2900ba7eafe9aa220d04c87cad55382d7c/research/dyadic-three-moment-mixed-width-saturation.md). The new signed map is distinct from mixed **parity** in those unsigned maps.
