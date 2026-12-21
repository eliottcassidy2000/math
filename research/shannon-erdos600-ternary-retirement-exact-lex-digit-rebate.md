# Exact ternary retirement rebate and its log-periodic correction

Extension of [Heraclitus's leading-order theorem](https://github.com/eliottcassidy2000/math/blob/d347f9bc0010338629cd77eead0e6b7728f270f2/research/heraclitus-erdos600-ternary-retirement-optimal-leading-rebate.md). Work in the ternary Hamming graph H(d,3), with one triangle on each edge, and the minimal legal nonempty retirement R={0,1}^d of k=2^d sites. Restore order 3^d by doubling k surviving sites, keeping the full surviving fibers. Every surviving edge still has one or two pages. This is a sparse-host optimization, not a resolution of Erdős #600.

## Theorem

For every d>=6 the exact maximum edge gain is

    G_d = d 2^(d-1) + sum_{0<=i<2^d} s_3(i),

where s_3 means ternary digit sum. Consequently the O(2^d) correction to the leading coefficient is not a fixed constant times 2^d: it is a continuous nonconstant log-periodic function evaluated on the irrational rotation d log_3(2).

**Proof.** All minimal retirement sets are coordinatewise relabelings of R by the cited first-retirement theorem. Retirement costs exactly 3dk/2 edges: each retired vertex has old degree 2d and the retired binary cube has dk/2 internal edges. For any clone set C of k surviving sites, doubling contributes the sum of its degrees in the surviving graph plus its internal edges; thus gain is at most dk/2+e(C). Lindsey's edge-isoperimetric theorem for Cartesian powers of complete graphs states that lexicographic initial segments maximize induced edges at fixed size. See J.H. Lindsey II, *Assignment of numbers to vertices*, American Mathematical Monthly 71 (1964), 508–516; and the equal-factor case of [Azizoglu and Egecioglu's primary research paper](https://sites.cs.ucsb.edu/~omer/DOWNLOADABLE/SIDMA_hamming04.pdf).

In a lex initial segment, the vertex corresponding to ternary integer i has exactly s_3(i) earlier neighbors (replace one digit by any smaller digit). Hence e(C)<=sum s_3(i). To attain this bound, put C entirely in the sector with first two digits 2,2. This has 3^(d-2)>=2^d positions for d>=6, and no retired neighbor. Take its first k lex words. The induced optimum edge count is the same as in the larger cube, because leading zero digits contribute nothing. Every selected site retains degree 2d, so the upper bound is attained. All surviving lines have either one or three surviving sites; the three-site line after doubling is complete tripartite with fiber sizes in {1,2}. Thus it is a legal cap-two repair.

## Exact fast evaluation and the phase law

Set F(k)=sum_{i<k}s_3(i). For every digit place s=3^j, write k=3sq+as+b, 0<=a<=2, 0<=b<s. Its contribution to F(k) is

    3sq + s*a*(a-1)/2 + a*b.

Summing over j=0,...,floor(log_3 k) evaluates the exact optimum without enumerating the vertices. Equivalently let psi be the continuous 1-periodic function whose values on [0,1] are 3x for x<=1/3, 1 on [1/3,2/3], and 3(1-x) thereafter. The contribution is k - s psi({k/(3s)}).

Write A=floor(log_3 k), u=k/3^A in [1,3). Then

    F(k)/k-log_3 k = D(u),
    D(u) = 1-log_3 u - (1/u) sum_{h>=0} 3^(-h) psi(3^(h-1)u).

For integer k the sum actually terminates: all h>=A+1 arguments are integers. For real u the series converges uniformly; D is continuous and D(1)=D(3)=0, so t -> D(3^t) is continuous periodic. At u=2, D(2)=1/2-log_3 2<0. Entropy gives D(u)<=0 by density of ternary rationals and the earlier edge bound. In particular

    G_d / 2^d - (1/2+log_3 2)d = D(3^{ {d log_3 2} }).

Since log_3 2 is irrational, the sequence of phases is equidistributed. The normalized corrections have no limit, their accumulation set is the entire interval [min D,0], and their empirical law converges to the pushforward of uniform phase on [0,1]. This is an exact discrete fractal correction, not a stochastic assumption.

## Three archive lifts

* [Gilbreath weighted Ferrers wrap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-ferrers-weighted-wrap-log-phase-survives.md): the same irrational log-phase mechanism survives averaging; here the observable is a digit deficit, not a prime height.
* [Zeckendorf divisor staircases](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/divisor-staircase-zeckendorf-packing-and-twin-sandwich-mark.md): independent chain layers and legal nonoverlapping reads become independent ternary digit layers in the lex certificate. The aggregate count can be recovered by a logarithmic stack.
* [Cap-two Gilbreath wall fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cap-two-wall-fibers-constant-stack-entropy.md): passing from two available symbols to three changes a binary wall into a ternary carrier. Here two fixed guard symbols isolate all clone degrees, and the remaining ternary stack pays the exact isoperimetric budget.

The gain still occurs in a graph with O(d3^d) old edges, far below the extremal order relevant to the original question. The portable conclusion is that entropy loss in this marked product model has an exact digitwise certificate and a deterministic log-periodic correction.