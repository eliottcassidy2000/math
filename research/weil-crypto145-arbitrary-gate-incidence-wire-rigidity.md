# Exact arbitrary-gate wire cost of named incidence readouts (directory 145)

[Source introduction](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000145-arbitrary-gates-superlinear-bound/README.md) motivates counting wires rather than gates. This is a standalone finite information bottleneck lemma for linear mappings, not the source's sorting lower bound.

## Model and bottleneck theorem

A directed acyclic circuit over F_p has separate input sources and named output sinks. Each wire carries one field symbol; a gate may apply an arbitrary function of its incoming symbols, with unbounded fan-in and no restriction on depth. Count wires, including wires from source to output. Unused inputs can be discarded.

Let the desired map be linear, y=Mx (an affine constant makes no difference). Suppose every nonzero column has support size one or at least two, and the columns having support at least two are pairwise linearly independent (nonparallel). Let m_1,m_2 count these two classes. Let k be the number of multi-supported input sources whose fan-out is exactly one in the particular circuit.

**Theorem.** Every such circuit uses at least
                             m_1+2m_2+k
wires. If a multi-supported input is used only once at its source, it necessarily creates an EXTRA wire beyond the two-per-input direct resource bound.

Proof: sources with a nonzero column must have at least one outgoing wire. The m_2−k multi-supported sources not of outdegree one have at least two. Thus at least m_1+2m_2−k wires emanate from source nodes.

From each of the k exceptional inputs follow its unique directed path until the first gate of outdegree at least two. Such a gate must exist: if no branching occurs along the path, it can reach at most one output sink, whereas this source affects at least two outputs. No two of the k paths can have the same first branching gate (or meet at all before that gate). Otherwise varying the two dedicated input symbols with all other inputs fixed could affect outputs only through a common one-symbol bottleneck. There are p² distinct desired output vectors by independence of the two columns, but at most p possible values of that one gate output, contradiction. Therefore the k first branching gates are distinct nonsource nodes, each with at least two outgoing wires. Adding these 2k wires to the source count gives the bound. This proof works regardless of nonlinear gate computation, fan-in, or depth.

More generally if removal of a set of s internal one-symbol wires separates selected input nodes I from selected output sinks J, then rank of M[J,I]≤s: fixing other inputs, the s-wire cut transcript has at most p^s possibilities and determines those outputs. The two-source bottleneck used above is the s=1 case.

## Incidence readout exactness and rigidity

Let G be a named simple graph with edge inputs x_e∈F_p, arbitrary fixed orientation of each edge, and output at each named vertex the signed sum of its incident variables. In characteristic two this is the named parity-of-degree-flips register of a tournament. Each column has exactly two distinct nonzero coordinates and no two columns are parallel, because edges are distinct. The theorem gives W≥2|E| (and a penalty k for singly-used inputs). Direct sum gates at the vertices attain 2|E| wires, so
                             W_min=2|E|.
Moreover any optimum uses every input at fan-out exactly two, and has no internal-gate-to-gate wire. Its readouts are direct sums of the named relevant inputs. Indeed equality forces k=0; the source wires already account for the entire budget. For nonzero columns the only possible two relevant sinks are their two named endpoints. This is a rigidity statement, not just a linear lower bound.

The same proof gives an exact two-shore read budget. Retain output vertices only in S⊂V and discard inputs having both endpoints outside S. Edges internal to S have distinct two-supported columns; edges crossing S to its complement have singleton columns (which may repeat). Therefore the exact minimum is
                     2|E(S)|+|δS|,
attained by direct named readouts. A tournament on n vertices, with named selected shore of size s, costs s(n−1) wires; all named scores cost n(n−1). The same formulas hold over any F_p in the one-field-symbol wire model, giving the user's p-option generalization. These are counts of wires for separate output sinks, not bits obtained for free from previously computed outputs.

## Mixed triangle observable as a different cut

In the mixed triangle bank of the [rook-grid residual rank theorem](https://github.com/eliottcassidy2000/math/commit/9a17e1e25aa67585b952e907d782d10ebcb20cfd), fix all internal shore bits and ask for the cross-variable contribution alone. If every mixed triangle is output, the matrix on the ab cross-variable inputs consists of rook-graph edge differences, i.e. the transpose of an oriented incidence bank. Each cross-variable appears in a+b−2 outputs. For a,b≥2, these column supports are distinct unless the rook graph is just a single edge (not in this range); each has weight≥2. Thus any arbitrary-gate circuit has ≥2ab wires, with the same dedicated-source penalty. The direct gate upper bound is 2|E(R)|=ab(a+b−2). This leaves a gap for a+b>4; the exact incidence result above does NOT transfer automatically to the transposed incidence. This distinction supplies a concrete matrix-action frontier.

## Historical joins

- [Seven–twentyone Mersenne gather/scatter incidence](https://github.com/eliottcassidy2000/math/blob/3738fd76a44da2077be376358efa5f7c66a1f543/05-knowledge/results/seven_twentyone_mersenne_openai_math_20261006.md): two linear passes through a small rank space are cheaper than a dense direct operator. For the single named incidence pass our rigidity theorem says no arbitrary intermediate gate yields even one wire saving.
- [Chan–Pak threshold communication rank product](https://github.com/eliottcassidy2000/math/blob/3738fd76a44da2077be376358efa5f7c66a1f543/research/nemenyi-chan-pak-threshold-communication-rank-product.md): transcripts must distinguish a rank-bearing set of inputs despite a small output. Here the separating transcript has exactly one symbol, giving the sharp two-source bottleneck even for arbitrary gates.
- [Named triangle mod-four score parity clock](https://github.com/eliottcassidy2000/math/blob/3738fd76a44da2077be376358efa5f7c66a1f543/research/hadamard-triangle-mod-four-named-degree-parity-cut-clock.md): the two parity shores retain named residue data. Their basic acquisition cost is exactly s(n−1) wires for each selected shore, which is independent of the phase bias subsequently computed.
- Peer [pinned scalar triangle-parity AND tariff](https://github.com/eliottcassidy2000/math/blob/3738fd76a44da2077be376358efa5f7c66a1f543/research/hadamard-triangle-parity-and-gates-exact-arc-pin-tariff.md) prices multiplicative operations after XOR is free; this theorem prices the XOR-like incidence transfer even when *every* gate computation is free. Distinct resource models, so the bounds do not contradict or combine into a superlinear unrestricted lower bound.

This is an exact finite wire theorem for a concrete linear map, not a sorting lower-bound proof or a PH separation.
