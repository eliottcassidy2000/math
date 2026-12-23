# No universal gain of two through eight ordinary vertices

**FINITE-EXACT.** In each of two tournaments place an arbitrary ordinary prefix $D$ of order **zero through eight**, followed by a common transitive guard $g$ of any length, then a common transitive word $w$ of length $n$. All ordinary cross arcs go forward. Add two named apices, each with any contacts on its own prefix, either arc between them, and the common win bits on $gw$. Each letter encodes twice the first win bit plus the second. The prefixes may even differ in order.

For every fixed choice of these data except $w$ and every $n\ge4$, the difference of the two Hamilton path counts **cannot equal two on all $4^n$ words**. The same holds with a right terminal by converse. The fixed guard is outside the allowance of eight vertices. The result also holds if in prefix convention the free word has an additional fixed ending $00$ after its $n$ sites, by the guarded row span below.

This is the obstruction for a *fixed* pair. In particular it explains why a nonconstant correction is relevant even at the size of the [area construction](chan-pak-eight-vertex-area.md) and the [second, diagonal construction](chan-pak-terminal-scale-dichotomy.md). For the guarded family $0\,33w00$ the latter paper now gives a sharp order estimate even for adaptive choice among prefixes of order up to eight. Indeed the common initial $033$ is a guard (or absorb its first 0 into the prefix for the estimate), the terminal $00$ gives the row span, and the uniform height upper bound is automatic for bounded order. There are $\Theta(4^n/\sqrt n)$ successful words in the union. For the lower bound use the area pair with the initial zero counted in a **common guard**, taking $w=0z$ with $z$ otherwise free.

## Reduction to three tests

Reverse every arc and reverse the ordinary order of blocks. The [seventeen readings and guard lemma](chan-pak-terminal-guard-interpolation.md) give the following necessary conditions.

* Constancy at a single indicated width implies the same gain at **every** width, including zero. Extra final $00$ becomes initial $33$ in the terminal convention.
* With a nonempty guard only the letter nearest $D$ matters. With no guard, universality would also work after fixing any one letter.
* The ordinary heights $H(D)$ must agree. They are the first reading, unchanged by inserting a chain guard.

Thus test only the guard letters $0,1,3$ in the original prefix convention. Interchanging both apex names trades 1 for 2. Both apex directions are included, including pairs where they differ.

## A separating integer test

For each guard we can rule out **all** candidate pairs without storing their seventeen readings. Let $H(w)$ include the fixed guard. Form the following single necessary test in $\mathbb Z/2^{64}$,
$$
 \Phi=H(\varnothing)+\sum_{i=1}^{48} z_i\big(H(w_i)-H(\varnothing)\big).
$$
A constant difference two forces a difference two of $\Phi$ in this ring. For every ordinary height class the sorted list contains **no** such pair, including across wraparound. This is a one-sided test with no statistical inference. A collision would require further work. The same 48 probes and coefficients are used for all boards. The generator `mt19937_64` is seeded with 519. At zero-based probe index $i$ read $1+(i\bmod8)$ successive low two-bit values in reverse word order and use the next entire value as coefficient.

**Reproduction.** Run the [standalone C++17 checker](../04-computation/experiments/chan_pak_terminal_eight_census.cpp) with assertions enabled.

    c++ -O3 -std=c++17 04-computation/experiments/chan_pak_terminal_eight_census.cpp -o /tmp/cp-census
    for g in 0 1 3; do /tmp/cp-census "$g" || exit 1; done

The ordinary classes by order are $1,1,1,2,4,12,56,456,6880$, starting at order zero. Each guard checks $917203242$ decorated representatives, including repetitions under ordinary automorphisms. There are $2\cdot4^d$ decorations per representative of order $d$. To generate the classes, add one vertex in all ways and identify orders by the lexicographically greatest row list among permutations nondecreasing in outdegree. This enumerates every class by deleting any one vertex in reverse.

To evaluate $\Phi$ the checker propagates the [24 acceptance entries](chan-pak-eight-vertex-area.md#why-one-edge-of-the-walk-survives) backwards through the probes, combines them linearly, and propagates the guard. For each ordinary permutation make two cuts, allowing empty slots. The cuts must include every backward adjacency and this suffices. Record the end of slot zero, the start and end of slot one, and the start of slot two. Each present later start requires a win at its apex. The remaining weight is a function of at most two bits, the two tested slot ends. Expand it in the multilinear basis $1,x,y,xy$, multiply by the required start bits and identify repeated bits by $x^2=x$. A subset sum over submasks evaluates the polynomial simultaneously on every pair of win masks. This includes singleton slots and the empty ordinary prefix.

## What the two obstructions leave open

* The [original marked flip](chan-pak-remarking-23-and-seven.md) adds $2H(X)$. The [adaptive one-apex bound](chan-pak-adaptive-marked-cut.md) rules out a full four-letter repair in that cut even for unbounded ordinary order at the ternary scale. The [Pollock doubling identity](chan-pak-1021-transport.md) on two related addresses does not remove that obstruction.
* Independent contacts for both apices give a [universal gain of six](chan-pak-terminal-guard-interpolation.md) but [literal division of the regular seven response](chan-pak-regular-seven-division.md) fails. At eight, the area trade can keep every input contact by **permuting** the chain and adding two sites chosen from the word. The image of that encoding is a restricted subset of words.
* **OPEN.** The census says nothing against larger fixed pairs or differently marked guards. The count of words also does not certify distinct heights. [Signed dyadic trees](chan-pak-signed-dyadic-trees.md) force actual heights in repeating bands. The independent [parity menu](chan-pak-parity-menu.md) reaches every odd lower target from 23 through 249999999 by finite computation. Neither result proves unrestricted coverage.
