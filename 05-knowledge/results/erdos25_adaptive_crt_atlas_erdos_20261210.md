# Erdős #25: an adaptive CRT atlas

**Restricted theorem and strict separation.** The one-pool overlap test need only hold locally, with different pools and arbitrarily different finite width bounds on different arithmetic charts. The uncovered chart mass bounds the possible excess, even if no single global set of bridge primes meets the earlier excision criterion. The unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open.

## 1. What is known on a chart

Let \(A\) be the union of positive integer hits \(x\equiv a_i\bmod n_i\) with \(x\ge n_i\). Write \(U=\bigcup_i(a_i+n_i\widehat{\mathbb Z})\) and let \(\mu\) be normalized profinite Haar measure. Fix a chart \(P=b+Q\widehat{\mathbb Z}\), \(0\le b<Q\). Substitution \(x=b+Qt\) transforms the rules exactly:
\[
g_i=\gcd(n_i,Q),\qquad
g_i\mid(a_i-b),\qquad
q_i=n_i/g_i,\qquad
t\equiv (Q/g_i)^{-1}(a_i-b)/g_i\bmod q_i .
\]
The divisibility test is necessary and sufficient for a rule to have any address in the chart. The inverse is legitimate because \(\gcd(Q/g_i,n_i/g_i)=1\), **not** because \(Q\) and \(q_i\) must be coprime. If \(q_i=1\), this rule eventually fills the chart. Discard \(t=0\). The actual clock is \(b+Qt\ge n_i\), which implies \(q_i\le 2Qt\).

Call a chart *certified* if the reduced rules satisfy the [averaged crossing-width theorem](erdos25_integrable_crossing_width_erdos_20261210.md) or the [tight bridge-excision criterion](erdos25_tight_prime_bridge_excision_erdos_20261210.md) on that chart. Include charts that are eventually filled or have no rules. The pool system, marks, and finite width budget may depend on the chart. In particular a prime dividing \(Q\) is allowed to occur in a residual pool with unbounded remaining valuation. It is the reduced compatibility relation that determines which primes must occur in one pool.

Both prior density proofs work with any clocks \(\tau_i\ge\gamma q_i\) for a fixed \(\gamma>0\) on a chart. For the averaged-width argument, if a projected modulus \(d\mid q_i\) is used by an activated rule by \(T\), then \(d\le T/\gamma\). Its count is at most \(T/d+1\le(1+1/\gamma)T/d\), which replaces the unit constant in each of the summable tail discards. First prove the Haar estimates, then send the discarded costs to zero at that fixed \(\gamma\). The finite witnesses become periodic regardless of their clocks. For bridge excision the exact same multiplier applies to the deleted carriers. Freezing again in a fixed \(Q'\)-chart replaces the clock lower-bound factor by at worst \(\gamma/(2Q')\), by the same positive-\(t\) calculation. Identical reduced moduli do not obstruct either argument: there are finitely many occurrences of each (at most \(\tau(Q)\) from distinct original moduli at the first reduction), and the variance estimates apply to indexed rules without distinctness. Therefore on a certified chart,
\[
X^{-1}|A\cap P\cap[1,X]|\longrightarrow \mu(U\cap P).
\]
Here the Haar on the new \(t\)-axis is the normalized conditional Haar on \(P\), since multiplication by \(Q\) maps \(\widehat{\mathbb Z}\) continuously and bijectively onto \(Q\widehat{\mathbb Z}\).

## 2. Gluing and a localized error bound

Let \(G\) be the union of any collection of certified charts. For every clopen set \(D\subset\widehat{\mathbb Z}\),
\[
0\le \limsup_{X\to\infty}X^{-1}|A\cap D\cap[1,X]|-\mu(U\cap D)
 \le \mu\big(D\setminus(G\cup U)\big).
\]
In particular, coverage of Haar-almost every point outside \(U\) by the chart atlas suffices. There is no requirement to cover the whole board or to supply uniform constants across charts.

For the lower bound, use finite prefixes of the rules in \(D\). For the upper bound, first note a useful heredity fact that does not require the chart criterion itself to survive refinement. If counts on a chart equal Haar in the limit, partition it into finitely many clopen pieces. On each piece the liminf is at least its own Haar union mass by the finite-prefix argument. If one piece had positive upper excess, then along its subsequence the whole chart would also have positive upper excess, since the other finitely many lower bounds hold on that subsequence. Thus equality on a chart passes to all its clopen subpieces. It follows that for any finite selection of charts, even overlapping ones with different moduli, exact convergence holds on their union intersected with \(D\): use finitely many disjoint residues modulo a common multiple. Bound counts on the periodic complement simply by its whole mass. The upper excess is at most the mass of that complement minus its intersection with \(U\). There are only countably many charts, so exhaust \(G\) by finite unions and use Haar continuity.

This does **not** interchange the chart modulus with the integer cutoff. It also does not claim that refining a chart preserves the original pool-width certificate. It proves refinement stability of the already established density equality.

## 3. An example with no working global bridge excision

Take pairwise disjoint nonempty finite banks \(R_j\), \(j\ge1\), of primes greater than \(3\), with \(\sum_{r\in R_j}1/r\ge j\). Reserve separately a supply of odd private primes \(t\) with divergent reciprocal sum, by splitting the primes into two divergent reciprocal subseries. Use each \(t\) at most once and keep them out of every \(R_j\). All rules of block \(j\) live on the chart \(P_j=\{v_2(x)=j\}\).

* For each \(r\in R_j\) keep the crossing pair of moduli \(2^{j+1}r^2\) and \(2^{j+2}r\), with residue \(2^j\) on their \(2\)-parts and \(0\) on \(r^2\) or \(r\).
* For every \(e>j+1\) and every residue \(a\bmod 2^e\) in \(P_j\), attach a bank of rules of modulus \(2^e\cdot3t\), with residues \(a,0,0\) on the respective coprime factors. The private primes for this fixed cell have divergent reciprocal sum.
* For every \(r\in R_j\), every \(e\ge1\), and every \(a\bmod r^e\), attach a bank of rules of modulus \(2^{j+1}\cdot3r^e t\), with residues \(2^j,0,a,0\) respectively. Again every fixed cell gets a private prime bank with divergent reciprocal sum.

A countable partition of a divergent positive series into divergent subseries exists: visit the banks in triangular rounds and give each visited bank enough fresh terms to sum at least one. The supplied primes therefore suffice; the original moduli are distinct. In each bank, independent private-prime tests cover almost every point in its base cylinder. For every fixed unbounded-depth coordinate used in the construction, this yields the following precise facts: for every \(E\), the union of rules in block \(j\) with \(v_2(n)>E\) covers almost every point in \(P_j\cap\{3\mid x\}\); the same holds with \(v_r(n)>E\) for any fixed \(r\in R_j\). Indeed choose a single depth \(e>E\) and union its base cells.

After restriction to \(P_j\), all nontrivial compatible gcds of reduced moduli are supported in the **one local pool** \(\{2,3\}\cup R_j\): each private prime occurs only once. In this pool the projected cylinders divide into one class for each of the two kinds of seed rule at each \(r\), one class of \(2\)-deep rules, and one class of \(r\)-deep rules per \(r\). At a point, each class is a chain: a seed class has one cylinder; the \(2\)-deep class fixes the \(3\)-part and varies only the \(2\)-part; each \(r\)-deep class fixes the \(3\)-part and varies only the \(r\)-part. Thus the width is at most \(1+3|R_j|\), finite on the chart, with no uniform bound over \(j\) needed. The odd chart is empty and \(\mu(\bigcup_{j\ge1}P_j)=1/2\), so the atlas certifies density.

No **global** bridge set \(S\) works in the tight-excision criterion. If \(2\in S\), for any \(S\)-smooth \(Q\) the discarded union covers \(P_1\cap\{3\mid x\}\) almost everywhere, of fixed positive mass. If \(r\in S\cap R_j\), it covers \(P_j\cap\{3\mid x\}\) almost everywhere, again independent of \(Q\). No list of divisor carriers can have arbitrarily small mass sum in either case. Otherwise \(S\) spares \(2\) and every \(R_j\). In the residual system the compatible seed pair forces \(2\) and \(r\) into one pool for every \(r\in\bigcup_jR_j\). As a result every second seed rule must have its full modulus in one common pool, no matter how the other primes or private markers are handled. In block \(j\), those second-rule projections form an antichain on any common address. On the projection of the second rule for \(r\), the expected number of those cylinders through that address is \(1+\sum_{r'\in R_j\setminus\{r\}}1/r'\), from the common \(2\)-part and independent odd parts. This makes the required global width budget infinite. Thus the new atlas can keep a genuinely deep bridge instead of paying to remove it.

**Open direction.** The bound says precisely where excess can survive: outside the whole regular atlas and outside the unactivated union. It still needs a structural argument that such residual addresses have zero excess in the general problem. In particular no local width test is shown to succeed on an arbitrary collection of moduli.
