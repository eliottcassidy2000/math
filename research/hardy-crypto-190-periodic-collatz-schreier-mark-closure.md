# 000190: Every finite Schreier mark is blind on the two Collatz rails

Cyclic traversal 2/223. Source [Subgroup membership is undecidable in a one-relator group and in braids on four strands](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000190-one-relator-membership-undecidable). Read intro, idea, boundary, counter machines, reversible port network, doubled square-root cosets, pentagon, longer cycles and braid embedding proof. No Lean build. The source's C5 RAAG mark construction explicitly applies to Collatz; we prove an exact obstruction to every finite quotient of that construction and a wider periodic classification.

## 1. All periodic invariant partitions of odd affine shortcut maps

Let a be positive odd, b odd nonzero, T(x)=x/2 for even x and (a x+b)/2 for odd x on all integers. For any finite palette, suppose f(x+r)=f(x) and f(T(x))=f(x) for all integer x. Let r0 be r stripped of all factors dividing 2a and let d=gcd(r0,|b|).

Then f factors through the orbits of multiplication by 2 and a on Z/dZ. Conversely every coloring of those orbits gives an invariant r-periodic f. In particular the largest invariant partition of the r-address bank has exactly
    sum_(e|d) phi(e) / |<2,a> in (Z/eZ)^*|
classes (the e=1 summand is 1).

Proof: f(2x)=f(x), so if r even, r/2 is also a period; iterate until period odd. Any residue now has an odd integer representative, making f(ax+b)=f(x) by f(2y)=f(y). If a prime p|a also divides the current period R, then f(x+R/p)=f(x) using f(ax+b); remove all such prime factors. This leaves period r0, with 2a invertible. Now f(2ax+b)=f(x)=f(2ax+2b), so b is also a period. Hence d is a period, and mod d the affine condition becomes multiplicative a, alongside doubling. Conversely these two multiplicative invariances imply shortcut invariance modulo odd d. Partition the residues by their additive order e|d; in that part the units act freely and each orbit has size |<2,a>|. This proves the count.

For both ordinary 3x+1 and 3x-1 (b=±1), **every** periodic invariant finite palette is constant, at every modulus. The positive and negative orbit graphs can have different components while their congruence-quotient invariants coincide. For the a=3 variants b=27,127,125: b=27 gives just one orbit even at modulus 27; at 125 the order of 2 is 100 so full units act and there are four orbits distinguished by 5-adic valuation truncated at 3. At b=127 and modulus 127, 2 has order 7, and 3 has order 126 (3^63=-1, 3^42=107, 3^18=4 mod127; check divisors of 126), so there are two orbits. More generally prime divisors of b coprime to 2a are the only surviving addresses, and their multiplicative order controls the remaining partition.

## 2. Explicit RAAG subgroup nonseparability

Use the source's exact six-generator H in A(C5) for the ordinary shortcut map and the target 1. In the source notation P(j,N) denotes H a0^j a1^N. The speed relations and the a3 wires give P(0,N)a3 a0^(-i)=P(0,T(N)), with i the residue of N mod 2. Both a3 and a0 commute with a4. Hence the mark f(N)=1 iff a4 fixes P(0,N) satisfies f(N)=f(T(N)). The source proves that f(N)=1 precisely for N eventually reaching 1; it explicitly constructs a two-sheet witness for the complement.

Now take any homomorphism to a finite group Q. Use precisely the same argument with cosets of the image of H, and define f_Q using the image of a4. The order of the image of a1 is a period of f_Q. The above theorem forces f_Q constant, and f_Q(1)=1 from the source's seed generator. Therefore for **every** N, the word a1^N a4 a1^(-N) is in the image of H under every finite quotient. At N=0 the word a4 is not in H, because 0 is a fixed point not reaching 1. Thus H is not separable, unconditionally, without deciding whether any positive Collatz counterexamples exist. The same argument transfers to the longer-cycle embeddings. If a positive counterexample exists, no finite action of this particular marked presentation will separate its word from H either.

This is stronger than a fixed depth bound: every finite modulus and every finite quotient fail on the whole marked family. It does not prove the Collatz conjecture or rule out nonperiodic marks or witnesses using different constructions. Compare the 189 result, where the balanced presentations themselves have no nontrivial finite quotient; here the ambient group may have many finite quotients yet none can separate this specific family.

## 3. Replay and links

Union-find replay over all odd a=3..13, odd b=-15..15, r=1..200. Join x mod r to T(x) mod r for x=0..2r-1. Independently construct multiplicative orbit components on d from multiplication by 2 and a. Check a bijection of components via reduction. 19,200 charts, 3,859,200 edge insertions, 1,929,600 address comparisons. Every predicted component partition agrees. The 127 example's orders can also be checked by direct order computation.

Three archival joins:
- [First-hit signed wedge and long joins](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/research/collatz-moving-wedge-first-hit-and-long-signed-joins.md): previous moving mark must remember the actual start's integer height, not just phase. The periodic theorem proves even unrestricted fixed congruence palettes cannot separate eventual connected components on either rail.
- [Neményi isothermal braid pentagon](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/research/nemenyi-isothermal-braid-pentagon-marked-tournament-tensor.md): a named pressure shear survives physical continuation despite constant endpoint matrix; likewise an infinite marked Schreier rail and its finite endpoint-observed actions are different information layers.
- Peer Erdős's [Zeckendorf sandwich divisor-board](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/research/erdos-zeckendorf-sandwich-divisor-board-sharp-common-depth.md) tracks actual 3-adic depths in two companion widths. Here only divisor types of b coprime to 2a can support periodic distinctions, explaining structurally the loss of all powers of 3 on the a=3 rail. For b=125 the four valuation layers also match the divisor-board idea exactly, while general b can split each layer by unit subgroup orbits.

Next cyclic index 191.
