# Degree 57 and compatibility of overlapping matchings

**OPEN.** The results below impose necessary conditions and give an equivalent smaller completion problem. They do not decide whether a degree-57 diameter-two Moore graph exists. For the basic matching model see [Less is Moore](https://arxiv.org/abs/2610.04815) and the repository's [prior exclusion of the small rooted groups](../moore57_eleven_20261227/HOLONOMY.md).

## Where the overlap matters

At any root there are 57 branches, each with 56 leaves. Write $P_{ij}$ for the matching from branch $j$ to branch $i$. The direct route and the two-step routes satisfy
$$
 P_{ij}+\sum_{k\ne i,j}P_{ik}P_{kj}=J_{56},\qquad P_{ji}=P_{ij}^{-1}.
$$
The same $P_{ik}$ occurs for all targets. Treating each list as an independently chosen Latin square loses this restriction. All graph statements here are **conditional on existence**, unless stated as equivalences.

| Result | What must hold |
|---|---|
| [Freely moving Fibonacci coordinates](MOVING.md) | Assign an independent coordinate on the other 55 labels at every one of the 3,192 leaves. At least 56 unordered branch matchings contain a transition outside the full affine group modulo 55. This applies to both remaining groups. |
| [Centralizers after deletions](MOVING.md#2-convert-a-second-fixed-point-into-a-permutation) | Even after any 55 matching deletions the closed group is transitive, and the stabilizer of one letter fixes no other letter. The proof compares the same two-route difference with a single permutation difference and gets norms four and two. |
| [Balanced splits](MATCH.md) | Independent $28+28$ splits on all branches fail on at least 52 matchings, or 56 if every branch is affected. This sharpens the earlier 39. |
| [Signs at different roots](SIGNS.md) | The boundary permutations of individual pentagons determine the alternating versus symmetric choice. The full matrix of transport signs has an extension satisfying $AT+TA=T$ modulo two, with $A$ the graph adjacency. At a symmetric root, at least 56 pentagon generators through **each** leaf are odd. |
| [The two roots on 55 labels](FIBONACCI.md) | The slot multiplier 8 is always realizable by a word. The multiplier $-7$ occurs exactly at symmetric roots. Reading 55 as the pairs of eleven letters requires changing the five-step coordinate. The largest common affine and pair action has order 110. |

The base-matching count, the count of pentagons through a leaf, and the boundary return around one pentagon have different domains. In particular a bad affine transition need not split a coset. The moving-chart theorem rules out a requirement of affine compatibility everywhere. A graph could have the required nonlinear transitions.

## A second exact approach

[The unsigned modular criterion](FRUIT.md) and [the one-word prototype](EXTEND.md) lead to [completion with 71 missing words](COMPLETE.md). Over any modulus at least seven, including 17, ask for 3,179 words of length 3,250. For each pair, require two coordinate differences in $\{\pm1\}$, 112 in $\{\pm2\}$ and all others zero. The signs and positions are free.

**Every such family extends to a full family and yields a Moore graph.** The proof reconstructs the visible incidences from a Gram matrix. The shared equations prescribe the missing adjacency operator on a column space. An odd cycle of paired incidences forces twice one missing column, and a norm bound forces that column itself to be integral. This proves an equivalence. Constructing the initial family or proving it impossible is still required. The proof's threshold of 71 and the [index 71 of the level-11 lattice](../moore57_eleven_20261227/TORUS.md) are obtained independently.

## The arithmetic questions

* [The floor defect and Catalan chain](THIRTY-TWO.md) identifies 15 uniquely among odd moduli with $4C-A-B=32$. For products of two distinct odd primes this defect is a power of two exactly for pairs of Fermat primes. The normalized prime triples are $(9,8,23)$ at 17 and $(12,11,32)$ at 23.
* [Ghost copies, fruit and the degree fixed point](FRUIT.md#real-and-imaginary-copies-of-the-two-signed-maps) puts the signed shortcut maps on the real and imaginary integer axes. The note gives the joint prime-power test for an imaginary unit obtained by doubling, the extra mod-three condition on $6Q\pm H$, and a smooth unit-rise ramp. The fruit threshold concerns that particular smoothing family.
* [Square sums and consecutive squares](SQUARES.md) connects 32 to the square-sum cycle and the four edges with common sum 36. A signed trace using only fourth-power multiples in the exponents recovers the exact prime count between successive squares by taking a ceiling, given the prime valuations of a binomial coefficient. Proving positivity uniformly remains the missing step in [Legendre's conjecture](https://arminstraub.com/pub/legendre-riemann).

## Checks and limits

All four scripts use the Python standard library. Run with assertions enabled from this directory.

```sh
python3 -B check_overlap.py
python3 -B check_coordinates.py
python3 -B check_fruit.py
python3 -B check_squares.py
```

The [overlap output](check_overlap.out) covers every wedge in the two smaller odd-degree graphs, 300 deletion controls, and the inequalities through 71. The [coordinates output](check_coordinates.out) checks all 2,200 affine maps in the indicated pair labeling, all cycle types on eleven letters, and the floor identities at odd moduli 3 through 125. The [fruit output](check_fruit.out) and [square output](check_squares.out) record the respective finite domains in their linked notes. No run enumerates all candidate degree-57 graphs or provides a formal proof-assistant verification.
