# A halting-to-automorphism reduction would have an escape normal form

Conventions matter. Given the multiplication table of a finite group \(G\), put \(G_{n+1}=\operatorname{Aut}(G_n)\). The successor and comparison of finite isomorphism types are computable by brute force. Separate these three properties:

1. **Natural stabilization:** an inner map \(G_n\to G_{n+1}\) is an isomorphism, i.e. \(G_n\) is complete.
2. **Type stabilization:** \(G_n\cong G_{n+1}\).
3. **Bounded orbit:** some isomorphism type repeats, possibly with a period greater than one.

Natural stabilization implies type stabilization, which implies bounded orbit. The first implication does not reverse: for \(D_8=\langle r,s:r^4=s^2=1,\ srs=r^{-1}\rangle\), the eight maps \(r\mapsto r^{\pm1}\), \(s\mapsto r^j s\) form another \(D_8\), while its natural inner map has a nontrivial kernel. This is a stationary order sequence with nonstationary transport; see [Thomas's discussion of the finite dihedral example](https://sites.math.rutgers.edu/~sthomas/tower.pdf#page=107). For finite groups, Wielandt's theorem shows that hitting a centerless group is equivalent to *eventual* natural stabilization. The [transfinite termination theorem](https://jdh.hamkins.org/everygroup/) is not a decision procedure for the finite-stage question.

Bounded orbit is equivalent to an order bound: there are only finitely many finite isomorphism types below any order cap. If no type repeats, then \(|G_n|\to\infty\), not necessarily monotonically. A repeated type gives a finite certificate of the rest of the unmarked orbit, because taking automorphisms preserves isomorphism. This makes repetition-without-acceptance a decidable *receipt once it has occurred*, including for the natural predicate: completeness is invariant under isomorphism.

## Conditional theorem: eliminate the bad periodic branch

Assume there is a total computable compiler \(F\) from machine indices \(e\) to finite group tables, with \(e\) halting iff the orbit of \(F(e)\) satisfies either one of the first two stabilization predicates. Then there is also a total computable compiler for the same positive predicate with the stronger negative promise
$$
e\text{ does not halt}\quad\Longrightarrow\quad
G_n(F'(e))\text{ are pairwise nonisomorphic and } |G_n(F'(e))|\longrightarrow\infty.
$$

By the [parameterized recursion theorem](https://ocw.mit.edu/courses/18-404j-theory-of-computation-fall-2020/779043ea724131d008eae652d703938f_MIT18_404f20_lec11.pdf), construct a machine \(P_e\) that knows its own index \(i(e)\). It dovetails \(e\) with the tower of \(F(i(e))\). It halts if \(e\) halts, or if it sees a repeated type with **no** accepting stage in the prefix and repeated period. Set \(F'(e)=F(i(e))\). When \(e\) halts, \(P_e\) halts and the assumed reduction accepts. If \(e\) does not halt, a repetition without acceptance would make \(P_e\) halt, contradicting correctness of \(F\). A repetition with acceptance would also contradict correctness: \(P_e\) has no reason to halt (a bad earlier period is incompatible with any later acceptance). The remaining possibility is no repetition. In particular a reduction to either genuine stabilization predicate, if it exists, automatically supplies one to boundedness as well, **with the same positive predicate still respected**. This does not prove that an arbitrary reduction to boundedness can be upgraded to natural or type stabilization.

There is also a positive-side diagonal test. For **every total computable order budget** \(B(i)\), the assumed compiler has a halting input \(i\) whose tower escapes above \(B(i)\) *before the first acceptance*. Build a self-indexed machine which at each rung first checks acceptance (and loops forever if found), then halts if the order crosses the cap or if a repetition with no acceptance is found. Bounded non-crossing forces one of the last two cases, either of which contradicts the compiler. The first outcome is therefore forced. This gives concrete content to “must carry unbounded history”: a proposed uniform computable cap even on the **positive** runs would refute the claimed compiler, not just restrict its nonhalting clocks.

## Recamán and the tournament variant

The archived [Recamán landing gate](https://github.com/eliottcassidy2000/math/blob/7f3e9b741fd27643fc314184d2d99eff8f5409a7/05-knowledge/results/recaman_852655_landing_gates_20261201/README.md) separates a finite visit certificate from avoiding a target forever. Its current value is not a state: the next move reads the absolute index and the visited set. The finite-band proof says each value below a fixed cap can occur only finitely often. The distinct-type escape promise above gives the same kind of finite-band statement for a negative compiler output, by a different mechanism. It does **not** show that any particular missing Recamán value is eventually visited. Likewise the archived [marked tournament move squares](https://github.com/eliottcassidy2000/math/blob/7f3e9b741fd27643fc314184d2d99eff8f5409a7/05-knowledge/results/chanpak_joint_move_squares_20261201/README.md) show why a scalar readout cannot be treated as a state: two boards with the same count can have different next legal marked moves.

A drastic but precise relaxation is already universal:

**There is a single deterministic finite list of local tournament edit rules, plus an endpoint clock append, whose orbit is eventually fixed iff a given machine halts.** All inputs are unlabelled finite tournaments. The rules see constant-size consecutive strong components of their condensation order; they do not use a machine-dependent external transition oracle.

To construct it, take the tape and unique head/state alphabet of a fixed universal deterministic one-tape machine, with end delimiters and one clock symbol. Give each symbol a different strongly connected tournament of the same constant size. There are arbitrarily many choices: add three vertices to an arbitrary tournament on \(n\) vertices, orient a directed cycle among the three, give every old vertex an arc from the first and an arc to the second, and orient the third's old incidences uniformly. The result is strongly connected and yields at least \(2^{\binom n2}/(n+3)!\) isomorphism types. Encode words by ordered join of these blocks. A tournament's strongly connected components form a uniquely ordered list, so the word can be recovered from the plain unlabelled graph; the blocks aren't covert external colors.

A machine step rewrites the head block and at most one neighboring tape block (or inserts an adjacent blank at an end delimiter) by this fixed dictionary. Append one clock block past the terminal delimiter at each nonhalting transition. The next-step guard has a unique head and is dictated by the fixed finite transition table. A halt becomes an identity edit. Thus even if the tape and state repeat midrun, the entire tournament keeps growing; finite preimages still hold because each edit changes size by a bounded amount. This realizes the halt/escape specification without any group input.

The gap to the actual conjecture is explicit: replace these SCC edits by one honest application of \(\operatorname{Aut}\), with a uniform encoding of the tape, guard and clock and proof that no hidden automorphisms change the economics. Merely choosing marked transitions on a complete group is not a solution. A concrete next test is to realize one two-symbol update together with an independent clock increment **on all four update/clock corners**, before trying a universal rule set. That imports the joint-move-square test instead of trusting separate scalar reads.

An [independent escape-normal-form argument](https://github.com/eliottcassidy2000/math/blob/2bbbecb03938c06ef535d5f2ec78f21c3599cd00/research/nemenyi-automorphism-tower-recaman-escape-normal-form.md) also isolates the finite-band issue.

## A finite-terminal variant and the unique abelian reverse clock

The [Ledermann–Neumann order bound, in Sambale's effective proof](https://benjaminsambale.github.io/pdfs/nautos.pdf), lets one enumerate all finite predecessors of an explicitly given isomorphism type \(H\): bound \(|G|\) in terms of \(|H|\) and test every multiplication table up to that bound. Suppose a halting compiler is required to use a fixed finite menu of terminal types. At least one terminal type must have an infinite predecessor basin. Otherwise the preimage of the finite union of these basins under the compiler would decide halting. The tree of first-hit predecessor paths is finitely branching, so König's lemma gives an infinite reverse ray of pairwise distinct groups from one terminal type. That is a necessary condition, not sufficient for an undecidable basin.

**The only nonrepeating infinite reverse ray made entirely of abelian groups is, up to the starting position, the ternary chain \(C_{2\cdot3^k}\), with optional initial \(1\).** Here the direction is \(\operatorname{Aut}(C_{2\cdot3^{k+1}})\cong C_{2\cdot3^k}\), not a forward increment. This demonstrates that long positive runs with a single terminal group do not by themselves encode arbitrary computations.

To prove uniqueness, write \(H_j=\operatorname{Aut}(H_{j+1})\) along the reverse ray. A noncyclic abelian group has nonabelian automorphism group: on two cyclic summands of one Sylow group, use the two opposite shears with the natural reduction and inclusion maps. On the larger cyclic summand the composition through the smaller summand is nonzero, so the shears do not commute. Hence every sufficiently late \(H_j\) is cyclic, and its order strictly increases in the reverse direction since \(\varphi(n)<n\) for \(n>1\). The order is eventually even and at least six because it is a totient. A cyclic unit group at an even modulus of size at least six forces the modulus to be \(2p^a\) for one odd prime \(p\): CRT excludes two odd prime factors and an odd factor together with a factor of four; powers of two at least eight have noncyclic unit group. For consecutive large rungs one therefore has
$$
2q^b=\varphi(2p^a)=p^{a-1}(p-1).
$$
If \(a\ge2\), then \(q=p\) and \(p-1=2\), giving exactly the ternary step. Once a reverse ray leaves the ternary family, all later exponents must be one, since a step with \(a\ge2\) would have a ternary predecessor. The subsequent odd primes would satisfy \(p_{i+1}=2p_i+1\). No such prime chain is infinite: \(p_{i+t}\equiv2^t-1\pmod{p_i}\), and one may take \(t\) to be the multiplicative order of 2 modulo the fixed odd prime \(p_i\). Thus no escape from the ternary family leads to an infinite abelian ray. The allowed small starting types follow from \(\operatorname{Aut}(C_2)=1\) and \(\operatorname{Aut}(1)=1\).

The small target suggested by this classification is **an infinite reverse ray from a complete finite group with infinitely many nonabelian rungs**, or a robust proof of its impossibility in a specified solvable family. Either outcome would genuinely constrain fixed-terminal compilers. This is separate from the [nonabelian forward increment target](https://github.com/eliottcassidy2000/math/blob/9fd6214ab56b493d84e065710a136d3e36d4934d/research/euler-tower-abelian-checkpoint-no-increment.md).

### Do not confuse nonabelian padding with a new reverse mechanism

The bare requirement that all reverse rungs be nonabelian is easy to meet by padding. Take a finite perfect complete group \(K\), such as [\(M_{11}\)](https://docs.gap-system.org/pkg/atlasrep/doc/chap3.html), and put \(A_k=C_{2\cdot3^k}\). Since \(K\times1\) is the derived subgroup and \(1\times A_k\) is the center, both are characteristic and
$$
\operatorname{Aut}(K\times A_k)=K\times\operatorname{Aut}(A_k).
$$
This gives a nonabelian reverse ray toward the complete group \(K\), with exactly the same ternary scalar mechanism. Thus the genuinely new fixed-terminal test is an intrinsic reverse family not obtained by padding an abelian ray; merely finding a nonabelian group at every address does not supply a computational update.

### A mark-death variation with a computable no-death screen

Instead of whole-tower stabilization, ask whether a distinguished seed element is ever killed by the composite of the natural inner maps. This is a different reachability predicate. The weaker predicate “the kernel on the seed eventually stops changing” is always true for a finite seed and cannot encode halting.

Let \(K_j=\ker(G_0\to G_j)\). Then \(K_{j+1}/K_j\) is central in \(G_0/K_j\), since its image at stage \(j\) is central in the **whole** stage \(G_j\). Inductively \(K_j\subseteq Z_j(G_0)\), the \(j\)-th upper center. Anything outside the easily computed hypercenter \(Z_\infty(G_0)\) therefore survives every finite stage. In the useful special case that \(G_0/Z(G_0)\) is centerless, every kernel from stage one onward is exactly \(Z(G_0)\), so mark death is immediately decidable in that subfamily. This filter does not settle the mark-death problem for general finite seeds: being central in the ancestral image is necessary, not sufficient, for the next loss. That difference between a local mark and the whole rung is the point of the variant.
