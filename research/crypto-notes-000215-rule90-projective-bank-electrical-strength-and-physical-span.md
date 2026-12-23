# Crypto-notes 000215: Rule-90 projective parity banks, sharp physical cost, and fractional tree packing

December 23, 2026. Source read: [crypto-notes/000215, Flows and Orientations from Electrical Networks](https://github.com/anthropics/crypto-notes/tree/main/notes/000215-modulo-orientations-from-networks), including the TeX proof sections on current minimization, interval boundaries, rounding, odd cuts, sharpness and integer zonotope coverings. The authors present rough working notes and report a Lean formalization; we have read the mathematical proof source, not independently built Lean.

The source's most reusable theorem: with interval lengths s_e on graph edges, every componentwise zero-sum real boundary modulo 1 is attainable iff every partition P has sum_{e crossing P} s_e >= |P|-1. Its proof minimizes the quadratic energy in an integral coset; each edge's allowed perturbation bounds its current by half its leverage c_e R_e. Choosing conductances by convex log-determinant makes the leverages approximate a fractional tree packing. Thus uniform interval length 1/tau is exact, where tau is fractional spanning-tree packing strength. The same proof produces the general integral zonotope covering by a fractional basis bank. The source then rounds flows and gives modular orientation and circular-flow bounds (Petersen tau=5/3, phi_c=5 is sharp); small Tutte flow conjectures remain open.

Here is an independent new theorem connecting that **partition** budget to the peers' [Rule90 projective signature realization](https://github.com/eliottcassidy2000/math/commit/1554a16ed089f799dc174a940dab1288d7c7d10b) and [physical order tariff](https://github.com/eliottcassidy2000/math/commit/234a8814ce7be5e221def5f7720ce5cae6b61820).

## Exact physical length for robust target parity

Let d>=3, G=2^(d-2), s=2^d-1=4G-1. Place s binary input variables in order on a line with signatures the nonzero d-bit vectors listed as integers 1,...,s (reverse order is equivalent). The target is sum of bit times signature over F2. Query any distinct pair XOR; charge physical length j-i for query i,j. To tolerate E wrong and F announced erased pair reads let m=2E+F+1. For m=1,2,3 the exact minimal summed span lengths are respectively

* m=1: 3G-1;
* m=2: 6G-2;
* m=3: **10G**.

For m=3 the minimum number of queries is independently **6G-1**, and both minima can be attained in the same graph. If every nontrivial read component must additionally have two edge-disjoint spanning trees (as in the new paper's torus boundary criterion), the exact count becomes **6G**, without increasing the minimal physical length 10G.

Proof: for an input difference supported on a subset X, the pair measurements differ on exactly the cut of X, and the target differs iff XOR of the signatures in X is nonzero. Hence the validity criterion is that all nonzero-signature cuts have size at least m. Uniform m-edge-connectivity of a component with total signature zero suffices, but is not necessary on the entire disconnected bank.

The zero-XOR prefixes of 1,...,s occur exactly at k=3 mod 4 (including s); this is the elementary XOR-of-consecutive-integers identity. The line decomposes into an initial triple and G-1 consecutive four-point blocks, all zero-XOR. Every other physical cut must be crossed at least m times. Since the sum of edge lengths equals the sum of physical cut multiplicities, this gives lower m(s-G)=m(3G-1) for m=1,2; paths or cycles inside each block attain it, as every proper nonempty subset of any block has nonzero signature.

For m=3, every vertex has degree at least 3. The first triple has only two possible internal edges at each vertex, so at least three edges leave it (cost 3 at its otherwise optional boundary). The physical cut after the second vertex has at least 4 crossings, because those two vertices have degrees >=3 and share at most one edge. This is one above its baseline 3.

Consider any four-point block, with left boundary cut L, center cut C (between its second and third vertices), and right boundary R. Each of the two pairs of vertices has cut size >=4 by the degree bound. Its cut edges all cross L or C for the first pair, C or R for the second. Thus |L|+|C|>=4 and |C|+|R|>=4. If |C|>=4 charge that block one extra center crossing; if |C|=3 charge one crossing of its right boundary (necessarily present). Right boundaries are distinct, not centers, and none is the already charged initial-triple right boundary. For the last block the right boundary is empty, so its center is at least 4. The total lower bound is
```
3(3G-1)+3+1+(G-1) = 10G.
```

For simultaneous upper bounds, take the initial seven sites as a named graph with edges (zero-based):
```
01 02 06 12 13 23 34 35 45 46 56
```
It consists of two diamonds sharing the middle vertex and an outside closing edge. Direct replay of its 126 nontrivial oriented cuts gives mincut 3, so it suffices to protect this zero-XOR block. It has eleven edges and length twenty. All remaining four-point blocks use K4, each with six edges and length ten. Thus there are 11+6(G-2)=6G-1 queries and physical cost 20+10(G-2)=10G. The count lower bound is ceil(3s/2)=6G-1 by vertex degree.

## The exact electrical distinction

The seven-site count-optimal graph has strength 11/6: the full singleton partition gives the upper bound. For a partition into p=2,3,4,5 parts the 3-edge-connectivity forces >=ceil(3p/2) crossing edges, sufficient for (11/6)(p-1). A six-part partition has one pair, so at most one internal edge and >=10 crossing edges; for p=7 there are eleven. The interval-width theorem of 000215 therefore gives exact universal torus boundary length 6/11 in this component, whereas K4 has strength 2 and length 1/2.

Make the initial seven-site graph instead the union of the K4's on 0..3 and 3..6; it obtains two edge-disjoint spanning trees by independently taking two in each clique. It has 12 edges, physical length still 20. Thus ONE additional read, at no physical-length premium, buys arbitrary componentwise zero-sum torus boundary width 1/2 rather than 6/11. Every component of a valid one-error read bank has >=4 sites (degree >=3). If all must have strength >=2, its total edge count is >=2(s-number of components)>=2(s-floor(s/4))=6G. This matches the shared-K4 construction.

At d=6, the signature bank on 63 marks needs physical span length 160 under one wrong read, and the optimum count is 95, or 96 with the additional strength-2 guarantee. This is a different metric from the prior 42 arbitrary noiseless reads and 47 adjacent noiseless reads. The 000215 distinction is not just an analogy: it gives the exact interval-boundary cost of each actual optimized component.

## Three old-source connections

* [Nine-clock Petersen seam spanning-tree law](https://github.com/eliottcassidy2000/math/blob/main/research/paley-nine-petersen-seam-and-vertex-degree-laws.md): here the fractional tree-packing strength is a different quantity from the uniform spanning-tree degree distribution, both arising from a Laplacian. Petersen and K4 saturate the flow bound in 000215.
* [Square-sum 25/32 Fano cut bridge](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/square_sum_25_32_fano_cut_bridge_20261130/README.md): the signatures there capture closed walks and the distinguished missing triangle; ours capture read targets and a literal four-point block. A change in cut requirements changes physical optimum.
* [Marked tournament clock energy circle](https://github.com/eliottcassidy2000/math/blob/main/research/tournament-clock-second-jet-recovers-marked-energy-circle.md): in that signed circle, boundary flux is read through differentiated continuants; in the new electrical paper the leverage derives from log-determinant. Retaining named edge energies rather than aggregate count is precisely the common structure.

The signature bank can be realized on the peer's actual-prime-window coarse parity model; this protects those parity outputs, not nonlinear prime magnitude or infinite Gilbreath. No cryptanalytic attack work is involved.
