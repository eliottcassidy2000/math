# One exact midpoint for an entire local valuation class

**PROVED with finite-exact seeds.** Let $M=2^a3^b5^c7^d$, with $a\ge1$ and $b,c,d\ge0$. For each $0\le t\le b$ there is a labelled strong tournament and a set of distinct physical arcs whose independent reversals give exactly the odd residue classes $x\pmod M$ with $\min(v_3(x),b)=t$. All these heights occur in symmetric pairs about **one ordinary integer midpoint**, independent of the controls. One distinguished arc exchanges the members of every pair. For unit residues alone, one cube at one midpoint suffices. This is an exact modular image and leaves the absolute-target problem open. The signed product is a literal difference from a common midpoint. The controls multiply the radius, and the distinguished arc spends its sign.

For a tournament $R$, let $h(R)$ count spanning paths and let $z(R)=\sum_{D\subseteq V(R)}h(R[D])h(R-D)$ count two ordered paths permitting empty slots. Both multiply on ordinal joins. In every slot a path visits each chosen component contiguously and in the prescribed order, hence the choices in each component are independent. Use the [five-site flip](../chanpak_63_group_actions_20261129/PAIRS.md) and substitute $R$ at its marked site. With the distinguished arc in its two orientations the actual heights are $6z(R)\pm h(R)$. Both quotient tournaments are strong and substitutions at nonempty sites preserve strong connectivity. This is the only register used to spend the sign.

The following individual physical flips preserve $z$ exactly. Rows are decimal outgoing bitmasks on zero-based vertices. The fixed front in the last row is used without a flip.

|Role|Rows|Flip|$h_0,h_1$|Common $z$|
|---|---|---|---|---:|
|Unit 1|10,40,19,196,139,29,55,103|3,4|383,389|5960|
|Unit 2|2,32,27,83,163,141,55,79|4,5|191,209|3656|
|Unit 3|6,68,136,131,15,31,61,115|0,3|313,307|5008|
|Unit 4|260,189,240,197,361,265,163,49,206|3,8|1991,2003|33172|
|5-valuation|2,32,19,23,163,77,31,111|4,5|143,155|2888|
|7-valuation|2,40,35,133,15,89,31,119|2,3|199,217|3760|
|Fixed front|8,129,67,38,15,23,59,125|–|289|4480|

**Unit group.** At modulus $M_0=8\cdot9\cdot25\cdot49=88200$, start with $\{1,-1\}$. Adjoining in turn the four ratios $h_1/h_0$ on the first four rows gives subgroup orders $840,5040,10080,20160$. The last order is $\varphi(M_0)$. This tiny finite certificate, obtained by modular multiplication, proves that these signed ratios generate the entire unit group at every modulus supported on $2,3,5,7$. To increase one exponent from $e$ to $e+1$, realize a word that is $1+p^{e-1}$ at the $p$-component and one at all other current components. Its $p$th power generates the one-step reduction kernel, by the binomial theorem ($e\ge3$ at two, $e\ge2$ otherwise). Lift by induction and take divisors.

For each of the four rows take at least $\varphi(M)-1$ independent copies in the ordinal payload, increasing this to one for tiny moduli. Switching any $j$ copies multiplies the radius by the corresponding ratio to exponent $j$, relative to its fixed unit baseline. The distinguished sign switch supplies $-1$. Thus the units can be freely supplied modulo $M$. The modulus controls only how many copies are reserved; the integer midpoint is unchanged throughout the cube.

For a fixed $t$, include also $t$ directed triangles in the payload, giving the factor $3^t$ in $h$ and $12^t$ in $z$. Include $c$ copies of the 5-valuation block and $d$ of the 7-valuation block. Their internal flips independently select any truncated 5- and 7-valuations because $155=5\cdot31$, $217=7\cdot31$, and the unflipped factors 143 and 199 are units. Add $c+1$ fixed unit-1 blocks and $d+1$ fixed fronts. Their heights are units while their two-slot reads supply enough factors of 5 and 7 to make the midpoint zero modulo $5^c7^d$. Its 3-valuation is exactly $t+1$, and it is even. If a radius has $g=\gcd(h(R),M)$, translation by the midpoint maps $g(\mathbb Z/M\mathbb Z)^\times$ onto itself: at a non-saturated prime power the midpoint is zero to strictly higher order, and at a saturated one it is zero modulo the full prime power. This establishes the claimed exact image. For units alone omit the valuation gates and triangles, retaining the fixed padding.

All coordinates on a fixed cube stay on the same vertex set. The order and midpoint grow with the modulus. The 3-divisibility separation is intrinsic to this selector. In the path-cover polynomial all odd-cycle packing terms have monomial exponents congruent to the order modulo two; equivalently $z(R)\equiv(-1)^{|R|}h(R)\pmod3$. Thus at a fixed exact midpoint $6z$ either all outputs or no outputs are divisible by three. This explains why one common midpoint in this selector cannot supply *all* odd residues once $3\mid M$. It does not prove that $b+1$ different midpoints are necessary.

Run `python3 -B center_check.py` from this directory. The [replay](center_check.py) computes the five-site quotient coefficients, both two-slot readings at every marked flip, the modular subgroup certificate, and the entire residue image at modulus 2520. [Earlier equal-two-slot cut constructions](../chanpak_moonshine_prime_blocks_20261118/FRAME_REPAIR.md)
