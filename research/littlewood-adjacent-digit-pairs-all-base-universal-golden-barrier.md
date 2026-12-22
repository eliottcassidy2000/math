# Universal adjacent-digit alphabet entropy: all bases, every nontrivial multiplier

Dec 22, 2026. Extends [the units-one block potential](https://github.com/eliottcassidy2000/math/commit/b0a81b72d32e1f1364069e894a3074ed964e2463) to all positive multipliers, including negative units, arbitrary adjacent input/output digit pairs, and every base B>=3. This does not assume long monochromatic runs.

## The result

Fix base B>=3, input alphabet I={a,a+1} and output alphabet J={d,d+1}, within 0..B-1. Let integer M>1 not be a power of B. Consider reals x such that x eventually uses I in its base-B fractional expansion and Mx eventually uses J. Strip any factor B from M (shifting a fractional digit tape by finitely many positions changes none of the eventual restrictions). Denote the remaining multiplier m>1, B not dividing m.

**If m mod B is neither 1 nor -1, then every compatible x is rational. Otherwise every compatible language has entropy at most log(phi) and Hausdorff dimension at most log(phi)/log B**, phi=(1+sqrt(5))/2. The uniform bound is sharp for the binary digit alphabet {0,1} in every base at m=1+B^h and also at m=B^(2h)-B^h+1, h>=1. For the decimal 6/7 alphabet itself the signed-trinomial latter family gives equality because it preserves the 2/3 baseline (its digit sum is 1 mod3).

This covers units that were not eligible for long-zero tapes, and also situations in which input and output choose different adjacent alphabets. It is an elementary bound for one arithmetic map; it does not settle pi's individual digit occurrence.

## Exact carry proof

For multiplication of an infinite fractional tape use c_i=floor(m times the normalized suffix tail at i), so 0<=c_i<=m-1. For sufficiently late digits x_i in I and y_i in J, the true equation is m x_i+c_(i+1)=B c_i+y_i. Read the transitions backwards from c_(i+1) to c_i; a carry plus input digit specifies at most one next carry, if the output digit is allowed.

A state can have two outgoing edges only if the two output residues for consecutive input digits differ by +1 or -1 modulo B. If m mod B is neither, every state has outdegree at most one, and an eventual infinite path in the reversed graph must eventually be a periodic cycle (no outside path can enter a cycle with a second incoming edge in the reversed graph). Equivalently, each recurrent component of the original backward graph is a simple cycle. The output labels also repeat, giving rationality.

Otherwise let eps be +1 or -1 with m=eps mod B; B>=3 makes the sign unique. Choose h maximal with m=eps mod B^h, and write m=eps+B^h K, K positive and not divisible by B. Read an h-digit input block X, with each digit a or a+1, from carry c=B^h q+s, 0<=s<B^h.

The low output block is just s+eps X modulo B^h. Its digitwise signed addition/subtraction has an incoming carry/borrow that is independent of branch choices: whenever both input options give allowed output digits, these outputs differ by eps, and lie in a nonwrapping adjacent pair within the usual digit interval. Thus both options have the SAME outgoing carry/borrow. If only one option is allowed its carry is fixed. If neither is allowed there is no h-block path. This proves that along a feasible h-block the branching positions are determined entirely by the starting carry, not the choices. Denote their number by b(c).

The next carry is c'=q+KX+e, where e=floor((s+eps X)/B^h) is independent of the feasible choices. For each position j within the block, the low j digits of c' depend only on choices at positions <j, and digit j depends only on choices at positions <=j. Hence the next-block feasibility and branching indicator up to j can be calculated in that order. If the current block allows both input choices at j, their c' values differ at digit j by K mod B nonzero, with the previous digits identical. The next-block incoming carry at j is therefore identical for the two choices, whenever their lower next-block digits are feasible. Branching at j imposes a unique residue of the next carry digit: for the positive sign the lower input option must give output d; for the negative sign it must give d+1. Both sibling options cannot branch at next-block position j.

Let V(c)=phi^b(c) for feasible c and zero otherwise. For each feasible successor c', write V(c') as product over its h positions of phi for branching, 1 for forced (and zero for infeasibility). Sum over all allowed current block choices in reverse order j=h-1,...,0. The total summand weight at a current forced position is at most phi; at a current branching position at most phi+1=phi², by the sibling exclusion. We may sum in reverse because every next-block factor at position j depends only on choices up to j. Thus the true carry adjacency G satisfies
```
G^h V <= phi^h V.
```
Every recurrent SCC has V>0 on all its states, since they can start an h-step path. Restricting this inequality to that component gives its spectral radius <=phi by the Perron row-ratio bound. The entropy upper bound follows since a finite input word has at most the number of carry states possible labeled paths: the starting right-end carry and the digits determine everything backwards. The separated base-B cylinder cover gives Hausdorff dimension <=log(phi)/log B.

## Sharp examples and how they relate to long runs

In the binary alphabet, m=1+B^h applied to binary U has carry-free coefficient u_i+u_(i+h). Being binary is equivalent to forbidding two consecutive ones in each h-lane, the golden mean shift. For m=B^(2h)-B^h+1 use the signed stencil u_i-u_(i+h)+u_(i+2h); it is binary iff each lane avoids 010 and101, equivalently all internal runs have length at least two. This too has Fibonacci entropy log phi. For B>=4 no carry cancellation can disguise a nonbinary literal coefficient (the difference from prescribed output has magnitude at most2 < B-1). For B=3 at the boundary, any hidden nonzero discrepancy with |d_i|<=2 must have all following discrepancies at the opposite extreme. Such a discrepancy sequence cannot persist here: signed stencil coefficient 2 would require both endpoints 1 and middle0 at every successive lane position, impossible; coefficient -1 would similarly require endpoints0 and middle1 forever. The binomial example for B=3 has direct nonnegative digits 0,1,2, so also valid. All sharp examples themselves can simply be constructed from the stated allowed shifts; this suffices for attainment in every base.

For decimal units-one multiplier with unbounded 6-runs, [zero-SCC/finite binary quotient](https://github.com/eliottcassidy2000/math/commit/3ce3defaa10662d0bd2929e0cf16b7cc6cb5eb1d) remains the exact existence criterion. The uniform entropy bound is stronger than a finite mantissa cover, and the rationality branch for residues other than ±1 applies even to tapes that never see long monochromatic blocks.

## Three old structural splices

- [March parity-routed triangular functional decomposition](https://github.com/eliottcassidy2000/math/blob/17eca360f59d50a7f18e8e325db16a87a6f6bc91/05-knowledge/hypotheses/HYP-3723-functional-decomposition-modulus-is-twice-the-staircase.md): isolate the named shift/transport step before comparing arithmetic scales. Here the sign eps and one exact congruence depth h control the whole low block.
- [Dyadic guard renewal exact lane score](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-dyadic-binary-guard-renewal-exact-lane-budget.md): independent residues after a coarse difference can retain distinct boundary marks; here the next-block transitions are coupled, and the branching potential handles them without assuming independence.
- [Rule 30 gap-share all-loss quasipolynomial deadline](https://github.com/eliottcassidy2000/math/blob/main/research/gauss-rule30-gap-share-all-loss-quasipolynomial-deadline.md): a potential on finite marked states prices each transition; the present potential is positive multiplicative, so the Perron bound follows for an arbitrary finite carry graph.

The entropy gap is uniform even as multiplier height grows, except for trivial base shifts. A proof about pi would still need actual independent arithmetic or digit-complexity information.
