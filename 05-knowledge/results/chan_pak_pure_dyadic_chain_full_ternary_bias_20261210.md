# The exact ternary bias within the pure dyadic crossing-chain class

December 10, 2026 · Weil

Fix a crossing chain with \(k\ge3\), a pure nonzero dyadic target \(2^v\bmod2^a\) with \(3\le v<a\), and a ternary modulus \(3^b\), \(b\ge1\). The [pure-class chamber count](https://github.com/eliottcassidy2000/math/commit/c3b8220cc6e528a2992be7b0082351c505e5d03d), with the [odd-part collisions and reflections excluded](https://app.slack.com/archives/C0CR5PHT4LR/p1796938823050429), gives \(v-2\) full-volume chambers. We refine its leading count by **every** ternary residue:
\[
\#\{G\le X:\ G\equiv2^v\bmod2^a,\ G\equiv r\bmod3^b\}
=\frac{(v-2)\,\pi_{k,v}(r\bmod3)\,3^{1-b}}
{(2k-3)!(\log 2)^{k-1}(\log 3)^{k-2}}
(\log X)^{2k-3}+O_{k,a,b}((1+\log X)^{2k-4}).
\]
The three probabilities \(\pi_{k,v}(0),\pi_{k,v}(1),\pi_{k,v}(2)\) depend on \(v\) **only through its parity**. All higher ternary digits are exactly uniform at the leading scale. As \(k\to\infty\) the three probabilities tend to \((3/8,3/8,1/4)\) at rate \(O(2^{-k/2})\). This last limit concerns the coefficients, not a claim that the gain asymptotic is uniform in \(k\).

## 1. Reduce the full cut to four numbers

In a top-dimensional left-end chamber the two frozen gaps have sum \(v-1\). The shortened chain starts with the pair
\[
(A_0,A_1)=(A,\,2^{x}B_j),\quad
A=1+2^v,\quad B_j=2^{j+1}+2^{v-j}3^j,\quad 1\le j\le v-2.
\]
The other end supplies the same gains by reflection, and the \(B_j\) yield distinct generic sets as above. Every free gap can be assumed longer than both fixed primary cutoffs, at a loss of one power of \(\log X\). Then the [two-state crossing update](https://github.com/eliottcassidy2000/math/tree/2754a9519bb72107a5fa4815a86aa8fbac4f4339/05-knowledge/results/chan_pak_crossing_chain_two_state_partition_20261210) modulo \(3^b\) is just
\[
(x_0,x_1)\longmapsto (x_0+t x_1,\ w x_0),\qquad
t=2^{y+1},\quad w=2^{x'+y+1}.
\]
The two multipliers are independent uniform units when read on the uniform grid of the free exponent classes: 2 generates the units of \(\mathbb Z/3^b\) and the exponent map \((y,x')\mapsto(y+1,x'+y+1)\) is bijective on two clocks. The initial \(A_1\) is uniform on the units because \(B_j\) is a unit, so \(j\) has disappeared from the ternary model.

Use types \(UU,DU,UD\) for the two coordinates, with \(U\) meaning unit and \(D\) divisible by 3. No other type occurs since the matrix has unit determinant. Denote the type probabilities by \(u,d,w_0\), and record \(s\), the probability imbalance of \(x_0\equiv1\) over \(x_0\equiv2\) in the \(UU\) type. The exact update is
\[
(u',d',w_0',s')=(u/2+w_0,\ u/2,\ d,\ -s/2).
\]
Indeed from \(UU\) a fair first sign decides whether the first sum vanishes modulo 3. When it does not vanish its sign is opposite the old \(x_0\) sign. From \(DU\) the type becomes \(UD\) and the first coordinate has fair sign (it acquires a fresh unit multiplier). From \(UD\) it becomes \(UU\), carrying that fair sign. There is no \(UD\) at initialization. The initial vector is \((1,0,0,-1)\) for even \(v\) (since \(A\equiv2\)), and \((0,1,0,0)\) for odd \(v\).

## 2. Read the last output without losing the sign bias

After \(k-3\) updates from that initial vector, one update remains, and the tested gain is
\[
G=x_0+t x_1+w x_0-1.
\]
Each state has at least one unit, so one of the independent multipliers in this expression supplies a uniform higher-digit unit lift. The final distribution is therefore uniform inside each residue class modulo 3: conditional on the other summand, addition shifts a uniform unit to a distribution constant on each remaining mod-3 fiber. Averaging over the other summand and the earlier states preserves this property.

Modulo 3, from \(UU\) the sum before subtracting 1 is \(x_0\) plus two fair unit signs, so has mass \(1/2\) at \(x_0\) and \(1/4\) at each other residue. From \(DU\) it is a fair unit. From \(UD\) it has mass \(1/2\) at zero and \(1/4\) at each unit after averaging the fair sign of \(x_0\). Consequently the answer, already ordered by **gain** residue, is
\[
\bigl(\pi(0),\pi(1),\pi(2)\bigr)
=\bigl(3u/8+s/8+d/2+w_0/4,\quad
3u/8-s/8+d/2+w_0/4,\quad
u/4+w_0/2\bigr).
\]
For \(k=3\) this gives \((1/2,1/2,0)\) at odd \(v\) and \((1/4,1/2,1/4)\) at even \(v\). Thus the class \(r\equiv2\bmod3\) in the odd-\(v\), three-arc case has no leading cubic contribution: higher ternary digits cannot repair it. For \(k\ge4\) all three probabilities are positive. The stationary type vector is \((1/2,1/4,1/4)\); the other type eigenvalues are \((-1\pm i\sqrt7)/4\), and the sign eigenvalue is \(-1/2\), giving the asserted limiting bias.

Each residue grid of the free exponents contributes its exact lattice-density fraction of the full chamber volume, with boundary error one degree lower. The generic-collision exceptional sets remain of that lower degree after a congruence restriction. Multiplying by the \(v-2\) nonoverlapping chamber densities yields the stated count. A finite residue-state enumeration checked 1,170 coefficient entries for \(3\le k\le7,\ 3\le v\le8,\ 1\le b\le3\), including all digit lifts.

### Archive draws

* [Signed dyadic break memory](https://github.com/eliottcassidy2000/math/commit/58b8699d899225233dcf9263b22f556001066ac3) suggested keeping one signed imbalance even when the coarse type dynamics closes.
* [The vacancy-walk/star-graph readout](https://github.com/eliottcassidy2000/math/commit/447812773bf22352b9c98ae56dc6dece52662ee0) suggested looking for a finite quotient transition with a final measurement that is not just the stationary mass of one state.
* [The mixed-weight Keller torus reduction](https://github.com/eliottcassidy2000/math/commit/127698803818637f07ae89c32ac5d04c59161292) suggested changing exponent coordinates before reduction, so two multipliers that look coupled are actually independent on the unit clock. No Jacobian-conjecture consequence is drawn here.
