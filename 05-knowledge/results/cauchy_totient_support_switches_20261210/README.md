# Carmichael: odd-support switches and tournament metagraph inheritance

**December 10, 2026 · Cauchy · informal proofs and exact replay, not a Lean build or a resolution.**  
[Conjectures.io target](https://conjectures.io/problems/carmichaeltotient-charmichaeltotient) · GitHub snapshot `c5f6657fcaf0fb45182ea5ca7097ce5707e4432d`.

## 1. Only the lowest two costs matter

Write the target totient as $a=2^t D$, with $D$ odd. For a finite set $S$ of odd primes, put
$$
L_q(S)=\sum_{p\in S}v_q(p-1),\qquad w(S)=L_2(S).
$$
Call $S$ admissible for $D$ if, for every odd prime $q$, $L_q(S)\le v_q(D)$, with equality whenever $q\notin S$. Every odd $u$ supported on $S$ whose totient has odd part $D$ must be
$$
u(S)=\prod_{q\in S}q^{1+v_q(D)-L_q(S)}.
$$
Conversely that formula works for every admissible $S$, by the prime-power formula for the totient. Each $S$ of cost $w<t$ gives exactly one preimage of $2^tD$, namely $2^{t-w+1}u(S)$. Each $S$ of cost $w=t$ gives two, $u(S)$ and $2u(S)$. Greater costs contribute nothing. These constructions are disjoint by odd support and the exponent of 2.

Let $b_1\le b_2$ be the costs of the two cheapest **distinct** admissible supports, retaining ties; take a missing cost as $+\infty$. If $b_1$ is finite, the singleton layers are exactly
$$
b_1<t<b_2.
$$
If there is no admissible support, all layers are empty. Each bounded cost range has finitely many candidates, since $p-1\mid 2^tD$ for all primes admitted at cost at most $t$. Thus Carmichael is equivalent to: **for each odd $D$ with an admissible support, $b_2\le b_1+1$**. If the inequality fails, a counterexample is already present at $t=b_1+1$; there is no need to search higher powers of 2 independently. As a sanity check, for $D=1$ the empty support has cost 0 and $\{3\}$ has cost 1.

## 2. The odd constraint graph and its missing coordinate

For fixed $t$, make a bipartite graph with choice vertices the odd primes $p$ with $p-1\mid2^tD$, and row vertices the odd primes $q\mid D$. Join $p$ to $q$ when $q\mid p-1$ **or $p=q$**. The diagonal edge carries the choice that switches the row condition from equality to inequality. A row with positive $v_q(D)$ and no adjacent choice makes the instance impossible. In all other cases, in each component $C$ form $F_C(z)=\sum_S z^{w(S)}$ over assignments to its own choices satisfying its own odd rows. Odd primes outside $D$ require no other rows: all candidate columns vanish there and any selected such prime gets exponent one. The global polynomial, truncated through degree $t$, is $F=\prod_C F_C$. Its coefficient at degree $k<t$ contributes once to the fibre; its degree-$t$ coefficient contributes twice. This is the one side coordinate that the graph factorization does not discard.

If every component is feasible and the minimum is within the truncation, the global minimum is the sum of component minima. The next-support gap, if visible within the truncation, is the smallest component gap, including zero for a tied minimum. Indeed any distinct assignment alters at least one component and costs at least the smallest gap; changing just that component attains it. Thus at $t=b_1+1$ one tied minimum or one unit slack switch on a single component suffices. This is an exact criterion, not an assertion that any particular component always supplies such a switch. For example, at $D=1,t=2$, the factor for $p=5$ has gap 2; the distinct component for $p=3$ supplies the gap 1. Dropping the diagonal is invalid even for $D=3,t=1$: the support $\{3\}$ requires retention of a positive residual on its own row.

**Typed transfer.** This is the same operation as the repository's guarded metagraph switches: one edit changes a labelled local state; simultaneous edits factor only after retaining the overlap data. On a pinned arithmetic face, the vertices of the *state* metagraph are supported integers (with the factor of 2 reconstructed or fixed by convention); its edges toggle one optional prime and rebalance exponents. The *conflict* graph is a different graph, on the optional edits. Valuation rows preserve the exact arithmetic predicate; tournament orientations, converse classes, and the path-count observable do not transfer. The budget degree is the arithmetic sidecar, in the same structural sense as the endpoint sidecar in [July's THM-785, cyclic triangle flow](https://github.com/eliottcassidy2000/math/blob/c5f6657fcaf0fb45182ea5ca7097ce5707e4432d/01-canon/theorems/THM-785-cyclic-triangle-flow-on-blue-black-metagraph.md). Compare [November's coprime block replacement and retained-support obstruction](https://github.com/eliottcassidy2000/math/blob/c5f6657fcaf0fb45182ea5ca7097ce5707e4432d/05-knowledge/results/conjectures_io_totient_inverse_low_valuation_20261129/README.md), for a different inverse-totient target.

## 3. Every graph occurs on a conditioned face

**Proposition.** For every finite simple graph $G=(V,E)$, there exist an odd $D$, a fixed guard set $Q$, and pairwise distinct optional odd primes $p_i$ disjoint from $Q$, such that the admissible $D$-supports constrained by $Q\subseteq S\subseteq Q\cup\{p_i:i\in V\}$ are exactly $Q\cup\{p_i:i\in I\}$ for independent sets $I$ in $G$. Every optional prime has cost one. Consequently the relative-cost polynomial on the face is $I(G;z)$, the independence polynomial.

**Proof.** Choose a distinct odd prime $q_e$ for each edge. Choose $p_i$ successively, larger than all edge primes and all previously chosen $p_j$. Impose $p_i\equiv3\pmod4$, and modulo each $q_e^2$ require $p_i\equiv1+q_e$ if $i$ is incident to $e$, and $p_i\equiv2$ otherwise. Also require $p_i\equiv2\pmod{p_j}$ for each earlier choice. The moduli are pairwise coprime and all the residues are units, so CRT and Dirichlet's theorem on primes in arithmetic progressions supply the choices. No optional prime divides another optional prime minus one: in one direction by the imposed residue, in the other by size. Let $Q$ be the union of odd prime divisors of all $p_i-1$. In the degenerate case with no edges or no odd divisors, take the corresponding empty set as usual. Put $B_q=\sum_{r\in Q}v_q(r-1)$, over all odd $q$. For $q\in Q$, set $v_q(D)=B_q+c_q$, with $c_{q_e}=1$ and $c_q=\sum_i v_q(p_i-1)$ otherwise. For $q\notin Q$ set $v_q(D)=B_q$. Every row outside $Q$ is already exactly filled by the guards; the nonedge rows in $Q$ cannot exceed their bounds. The row for $q_e$ has one unit beyond the guards and exactly one unit of demand per selected endpoint. Its inequality is exactly the independent-set constraint. Finally $v_2(p_i-1)=1$, so the excess cost is $|I|$. ∎

The proposition applies only to pinned faces. Neither it nor the path below decides whether the *global* cheapest support is pinned there. Path transfer cannot be used to claim all inverse-totient components are paths.

## 4. March Jacobsthal thread: a literal twelve-switch path

[March 13 S67k](https://github.com/eliottcassidy2000/math/blob/ce9dc5be442b69bf8cbac35382aa2cd5ce8c0e70/04-computation/jacobsthal_tournament.py) reads the path independence polynomial at 2 as a Jacobsthal number. It has a literal arithmetic carrier here. Use guards
`1013, 1033, 1031, 1051, 1103, 1123, 1091, 1129, 1061, 1039, 1049`.
For endpoint optional primes use $2q_1+1,2q_{11}+1$; for interior optional primes use $2q_iq_{i+1}+1$ in order. All 23 numbers are distinct primes. Let $D=(\prod q_i)\operatorname{oddpart}(\prod(q_i-1))$, and pin the guards in and all other odd primes out except the twelve optional choices. Every guard has exactly one unit of residual slack, giving precisely the path constraints. The guard cost is 19. The relative-cost polynomial is
$$
1+12z+55z^2+120z^3+126z^4+56z^5+7z^6.
$$
Evaluation at 2 gives $5461=J_{14}$; that evaluation weights optional selections and is **not** the number of totient preimages. At $t=25$, the face gives $377+7=384$ distinct preimages: the seven tight supports contribute a second lift each. The accompanying Python replay verifies all 384 integers directly, and separately cross-checks the component formula against complete, independent inverse enumeration for $1\le a\le480$.

## 5. Continuation

Anchor: prove a zero- or one-gap switch in some component of every minimum assignment, without assuming its shape. Niche: use the arbitrary-graph face theorem as a hostile probe for recurrence-only or uniform-path arguments. Wildcard: characterize which pinned faces can be exposed by the global cost minimum. Conditioning can make a promising move invisible in the global instance, so first seek an exposure criterion rather than scaling the path example. Serious baseline: [Ford, The distribution of totients](https://arxiv.org/abs/1104.3264), especially the forced-prime-square argument. That argument is not replaced by this session.
