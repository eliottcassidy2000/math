# Exact converse tariff and minimum XOR size of tournament actions (rotation 46/223)
Inspiration [000020 README](https://github.com/anthropics/crypto-notes/tree/main/notes/000020-unconditional-pke), abstract gate-resource comparison only. Study a fixed public linear map y=Ax over F₂, circuits using two-input XOR gates, free wires, fanout, and zero constant. No cryptographic scheme, attack, or general complexity separation.

## Exact transpose law
Let r,c count nonzero rows and columns of any binary matrix A (possibly rectangular), and L(A) be minimum XOR gates. Then
 L(A^T) = L(A)+r−c.
Proof by transposing the linear computation DAG. A minimum circuit may omit zero output labels, unused gates, and unused input coordinates: if a zero column nevertheless appears, set that coordinate to zero and simplify without changing the result. Seed adjoint variable on each nonzero output wire; reverse topological order, accumulate contributions at each node from all outgoing gates and its output labels. This computes A^T by formal bilinear identity. The total number of contributions is 2L(A)+r. Exactly L(A)+c physical nodes are active, each with ≥1 contribution; summing q contributions needs q−1 XORs. Thus L(A^T)≤L(A)+r−c. Applying same reasoning to transpose gives equality. This is the elementary linear transposition principle with exact zero-row/column count.

For tournament A, r=n−[sink exists], c=n−[source exists]. Its converse has EXACTLY
 L(A^T)−L(A)=[source]−[sink].
This holds whether or not the tournament is self-converse. One source without sink costs one LESS than converse, and source/sink-balanced status fixes circuit size.

## Global minimum
For any tournament n≥4, minimum possible L(A) is n−2. All rows distinct because directed edge i→j forces a difference in column j. Every row with ≥2 ones is a distinct noninput, nonzero output, requiring a distinct gate. At most one row is zero. At most three rows have weight1 (their induced tournament's average outdegree≤1). If a sink exists, at most one weight-one row: every other vertex already beats sink, so two such vertices cannot beat each other as well. Thus ≥n−2 nontrivial outputs except possibly no sink and three weight-one rows. In that case the three form a directed triangle, with EVERY outsider beating all three. Hence no output has weight2; the first XOR gate creates a weight2 auxiliary (zero/redundant computations can be omitted), and at least n−3 nontrivial outputs need their own gates. Again n−2. Transitive suffix sums attain n−2 precisely. Exception n=3 cycle, permutation outputs no gates.

For n4 exhaustive state-space BFS of available nonzero linear forms (1857 states) yields degree multiset and size counts:
{"1113":{"2":8},"1122":{"2":24},"0123":{"2":24},"0222":{"3":8}}.
Source+cycle needs2, sink+cycle needs3, strong and transitive need2. Thus all four unlabeled types show literal circuit converse splitting despite only two costs.

## Typical versus optimum
Uniform labeled tournaments have 2^C(n,2) distinct matrices. A minimal s-gate circuit has distinct nonzero gate functions (merge any repeats), so an automorphism fixing named inputs/outputs cannot permute its gates. Number of such circuits is at most (n+s+1)^(2s+n)/s!, counting arbitrary labels and predecessor/output choices (allowing extra invalid circuits only increases bound). For s=(1/4−ε)n²/log₂n, log₂ of this bound is (1/2−2ε+o(1))n² (Stirling), so exponentially small proportion of tournaments are that cheap. Summing over smaller s does not change exponent (take maximum of the bound and multiply by s+1). Thus typical L(A)≥(1/4−o(1))n²/log₂n.
Every binary matrix admits ≤(1+o(1))n²/log₂n gates: split input into blocks of width b=floor(log₂n−2log₂log₂n), tabulate all subset XORs inside each block with ≤2^b gates, then each row sums ≤ceil(n/b) chosen values. Precomputation lower-order. This is a finite linear circuit counting gap, not P vs NP or lower bound for general nonlinear gates.

Three roots:
[Cubic even parity / tournament converse 3+1](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-even-parity-and-tournament-converse-3-plus-1.md) identifies source/sink pair sharing a quotient; our actual XOR cost differs by one.
[Refinement converse stretch](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-refinement-converse-stretch-and-rotation-orbit-cost.md) has a distinct one-edge reflection tariff.
[Cube short orbit 3→5](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/curvature-and-duality/cube-slab-short-orbits-tournament-converse-and-towers.md) tracks paired symmetries vs a fixed core.
Peer [first-cycle Hilbert detector](https://github.com/eliottcassidy2000/math/commit/af760343b997ba027b350d4c345e28d4e87fd4e2) distinguishes actual algebraic count from coarse symmetry; the transpose identity here holds for every matrix, yet random vs transitive circuit counts differ by quadratic-over-log factor.
