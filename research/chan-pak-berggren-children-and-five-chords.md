# A ternary Pythagorean identity, five strong chord masks and eight reversible Hamilton counts

**PROVED.** There is a five-bit local identity on the primitive Pythagorean tree that reads the parity of a product of triangular numbers. The triple of child bits has exactly five possible values. They correspond, without dropping any of the five, to the strong orientations of the three chords of a directed four-vertex path. Two more bits distinguish the eight parent states. A separate eight-vertex tournament realizes the rule by changing five specified arcs. Its **ordinary integer** path count recovers even the unrestricted five inputs.

The inspiration is page 1 of the supplied *Public-Key Encryption from Three XORs and an AND Gate*. The object used here is solely the Boolean truth table
$$\Phi(x,y,z,e,t)=x\oplus y\oplus z\oplus et.$$
The number-theoretic assignment, tree identity and Hamilton realization below are independent of the paper's assumptions. In particular this tree is our construction. The copying tree on p. 120 of the paper is binary.

## 1. The missing bit of a triangular product

Use the [unary figurate conventions](chan-pak-figurate-operations-and-moore-transition.md). Of $n,n+1$ take $f(n)$ to be the odd number and $g(n)=\lceil n/2\rceil$ to be half the even one. Then $T_n=f(n)g(n)$ is both a two-dimensional simplex number and a three-sided polygonal number. In parity the odd factor disappears. It is important to keep the half **before** reducing modulo two.

At Euclidean parameters $m>n>0$ coprime of opposite parity, the triple is $(m^2-n^2,2mn,m^2+n^2)$. Use root $(2,1)$ and children
$$L=(2m-n,m),\qquad M=(2m+n,m),\qquad R=(m+2n,n).$$
These retain primitivity. To see the unique parent, the three new ratios lie respectively in $(1,2),(2,3),(3,\infty)$. Invert in the indicated interval to get a smaller positive coprime pair of opposite parity. The boundary 2 is the root and 3 is excluded by parity.

Define
$$Q(m,n)=T_m T_n\bmod2,\quad a=g(m)\bmod2,\quad b=g(n)\bmod2,\quad e=n\bmod2,\quad t=g(m+n)\bmod2=a\oplus b.$$
Writing $x=Q(L),y=Q(M),z=Q(R)$, one has
$$\boxed{Q(m,n)=\Phi(x,y,z,e,t).}$$
Indeed the child states $(e,a,b)$ are
$$L:(1+e,1+b,a),\qquad M:(1+e,1+e+b,a),\qquad R:(e,a+e,b)$$
in $\mathbb F_2$. Therefore $x+y=ea$ and $z+Q=eb$. This also gives an integer proof with a visible carry. Put $A=g(m),B=g(n)$ and $J(m,n)=AB$. Then
$$J(L)+J(M)+J(R)-J(m,n)=2mA+eA+nB.$$
Use $g(2m-n)=m-B+e,\ g(2m+n)=m+B,\ g(m+2n)=A+n$. Reducing gives the identity. The integer equality concerns $J$, which has the same parity as $T_mT_n$.

For any finite full ternary subtree the root bit is the XOR of all its leaf bits and the $et$ terms of all internal vertices. Every non-root internal bit appears twice. There is no global exception at the root. This works on irregular finite frontiers as well as whole levels.

## 2. The three-to-five transition with marks

Use the spine $1\to2\to3\to4$. Reverse the three chords $13,14,24$ relative to forward order according to the three bits $(1-x,1-z,1-y)$, least significant first. The numbers in the fourth column below are those masks. The last columns belong to a second construction in section 3.

| $eab$ | $xyz$ | $et$ as two bits | chord mask | $Q$ | $h_s$ | $l_s$ |
|---|---|---|---:|---:|---:|---:|
| 000 | 000 | 00 | 7 | 0 | 303 | 599 |
| 001 | 000 | 01 | 7 | 0 | 431 | 492 |
| 010 | 110 | 01 | 2 | 0 | 503 | 540 |
| 011 | 001 | 00 | 5 | 1 | 341 | 474 |
| 100 | 000 | 10 | 7 | 0 | 291 | 843 |
| 101 | 001 | 11 | 5 | 0 | 507 | 611 |
| 110 | 100 | 11 | 6 | 0 | 523 | 601 |
| 111 | 010 | 10 | 3 | 1 | 233 | 1026 |

All eight states are reached already at depth three, with multiplicities $5,2,5,2,2,3,4,4$ in table order. The root is 111. The three unobserved masks $0,1,4$ are precisely the nonstrong ones. Indeed a reversed $14$ closes the spine into a cycle, and in its absence one must reverse both short chords. This gives exactly the [five strong presentations](../05-knowledge/results/f_g_tournament_platonic_three_to_five_20261208.md) of one rigid four-vertex tournament. Both extra bits are needed for a lossless binary refinement since mask 7 alone has three preimages. The single product $et$ suffices just for $Q$.

The five masks can label the five points of $KG(5,2)$'s ground set. The ten unordered pairs, adjacent at disjointness, give the cubic Petersen graph. Each ground point omitted gives three pair partitions of the remaining four, accounting for its 15 edges. A degree-two pentagon requires choosing a cyclic order of the five masks. The tree does not supply a fivefold permutation symmetry. In fact its labelled child maps are permutations of the **eight** states generating a group of order 32, with coincident center and derived subgroup of order four. These finite group sizes follow by closure in the replay. In particular the group is solvable and contains no element of order five. It cannot descend to these five masks as a transitive group. Directly, the left child sends states 000 and 100 of mask 7 to different masks 6 and 2.

For the level frequencies let $D$ be the eight-by-eight matrix counting child states (rows are parents). Each column sums to three, and direct expansion gives
$$\det(\lambda I-D)=(\lambda-3)(\lambda-1)^3(\lambda+1)^2(\lambda^2+3).$$
Thus each state occurs $3^d/8+O(3^{d/2})$ times at depth $d$, by the spectral decomposition, since polynomial factors at eigenvalues of absolute value one are absorbed by the error. In mask order $2,3,5,6,7$ the limiting frequencies are $(1,1,2,1,3)/8$. The parity bit is one a quarter of the time. The unrestricted five-bit table is balanced, so pushing a uniform measure through that table would give the wrong tree frequency.

### A first automorphism step without a classification assumption

In fact the branch group is $G=V\wr C_2$, $V=\mathbb F_2^2$ acting by translation. Use coordinates $(a,b)$ above $e=0$, $(b,a)$ above $e=1$. Then $L$ exchanges the two sheets up to translations. The maps $R$ and $L^{-1}M$ toggle $a$ and $b$ independently on sheet 1 and fix sheet 0. Conjugate by $L$ to get the other two translations. Thus the pure swap $s$ is also available. The center and commutator subgroup are both the diagonal in $V\times V$.

The base $N=V\times V$ is characteristic. An element outside it centralizes only the four diagonal translations in $N$, so its centralizer has order eight. Thus no abelian subgroup of order sixteen contains such an element. An automorphism restricts to an invertible linear map of $N$ commuting with $s$ and sends $s$ to $s$ times an arbitrary diagonal translation. All such choices work. The commuting matrices are $\left(\begin{smallmatrix}A&B\\B&A\end{smallmatrix}\right)$ with $A+B$ invertible (use the diagonal subspace and quotient). Hence
$$|\operatorname{Aut}(G)|=4\cdot16\cdot|GL_2(2)|=384.$$
The action on the three nonzero central translations is the whole $GL_2(2)\cong S_3$ with a 2-group kernel. This gives solvable composition factors directly. Even after this automorphism step there is no five-cycle, let alone an $A_5$ composition factor. By contrast all permutations of five abstract points act on their pair-disjointness graph, giving an $S_5$ action on Petersen. Forgetting the branch labels changes the symmetry problem.

## 3. Five independently flipped arcs on a strong board

Take seven vertices numbered from zero with outgoing masks
$$(94,108,24,112,34,69,20).$$
Call this tournament $D_0$. It is strong and $H(D_0)=101$. Add an apex whose wins have initial mask 88. Toggle its comparisons with vertices $1,4,5,6,0$ respectively for $x,y,z,e,t$. Thus all inputs are independent literal arc flips. At every setting the apex beats 3 and loses to 2, so the full board is strong. Write $H$ for the ordinary directed Hamilton path count. Then
$$\boxed{\frac{H-23}{2}\equiv\Phi(x,y,z,e,t)\pmod2.}$$
All 32 values are distinct and between 233 and 581. The tree subset gives the $h_s$ column. The replay proves these finite facts by the recurrence for paths with a specified final vertex. Alternatively the quadratic contact theorem requires only one baseline, five single changes and ten pair changes to identify the polynomial. Its quadratic interaction modulo two has exactly one edge, between the two final inputs.

**Minimality within this model.** Require a single moving apex, five distinct independent contacts, a fixed assignment on its other contacts and the displayed parity equality on **all** inputs, with permutations and complements allowed. On a parent of five or six vertices this is impossible, even without strength, distinct heights or the lower bound. The verifier exhausts the 12 and 56 isomorphism types respectively, all choices of five contacts and all background settings. For each quadratic over $\mathbb F_2$, the test is one nonzero mixed pair with coefficient one on each of the three isolated variables. Necessity follows by expansion. Conversely complement the two interacting variables to clear their linear terms, then complement an isolated one if necessary to set the constant. At seven old vertices exhaustive minimality is unnecessary since the witness works.

Prepending a common binary word of ordinary value $U$ to the seven old vertices means a transitive chain beating the seven, with a 1 for each win of the apex against that chain. Begin at its most significant bit. To avoid confusion with the unary $f$, write $F$ for the binary inversion cost
$$F(0)=0,\qquad F(2u+i)=F(u)+(1-i)(u+(u\bmod2)).$$
For even $U$ the [tail formula](../05-knowledge/results/chanpak_prime_atoms_paired_septuples_20261202/README.md) gives
$$H_s(U)=h_s+l_sU+101 F(U).$$
The replay computes each slope by evaluating at $U=2$, where $F(2)=2$. On all 32 inputs the slopes are distinct. Consequently all heights remain distinct for sufficiently large $U$. Restrict $U,F(U)$ to multiples of four and the predicate remains unchanged. For positive $U$ the new chain preserves strength since the apex beats the first vertex and the last beats every original vertex.

## 4. The first exact obstruction and a last digit that removes it

To test the prime frontier, ask that none of the eight tree outputs have small prime factors. The full 32 settings cannot do this. For $U$ even, at least eight of the 32 outputs vanish modulo three at every possible $(U,F(U))$ residue, by the nine-case table in the checker. Among the eight tree settings all are units modulo three **exactly** at $(U,F(U))=(1,1)\bmod3$. On this class the [simultaneous septuple chart](chan-pak-zeckendorf-two-charts.md) $P(U)=37+27U+11F(U)$ vanishes modulo three.

Append a single 1 to the common word when using the auxiliary charts. Put $V=2U+1$, so $F(V)=F(U)$. In addition to all eight $H_s(U)$, we have the four ordinary counts
$$A=53+44U+9F(U),\quad P=65+54U+11F(U),\quad B=131+142U+23F(U),\quad B+2.$$
The two heights $7A,7P$ are attained exactly, and $B,B+2$ are a literal arc reversal by the [protected construction](../05-knowledge/results/chanpak_modular_complete_protected_bridge_20261202/README.md). If $U$ has no consecutive ones and ends in zero, then $V$ still has no consecutive ones. In addition $9P-11A=2U+2$.

Treat $u=U,v=F(U)$ as two residue coordinates. At every odd prime there is a point avoiding all twelve forbidden lines. For $3,5,7,11$ take respectively $(1,1),(0,1),(0,2),(0,2)$. At every larger prime at most twelve lines cannot cover the plane. The forms are nonzero modulo every such prime, as is immediate from the coefficients including at 23 and 101. The twelve linear parts are pairwise nonproportional over $\mathbb Q$ except those of $B,B+2$, which are parallel with distinct intercepts. Thus the local proportion excluded is $12/p+O(p^{-2})$ outside finitely many primes.

The [simultaneous sieve](chan-pak-twelve-count-sieve.md) proves that the repaired local classes can be used together up to a power of the target. It concerns bounded numbers of prime factors and leaves exact prime placement open.

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/chan_pak_berggren_children.py`. The [checker](../04-computation/experiments/chan_pak_berggren_children.py) requires only Python 3 and SymPy. It checks the parent states and group, the full contact truth table and minimality, and the small-prime tests.
