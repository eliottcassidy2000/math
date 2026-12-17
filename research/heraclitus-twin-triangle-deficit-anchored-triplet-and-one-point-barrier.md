# The Hardy–Littlewood triangle deficit: one triplet mean suffices, one-point GRH does not

Let A(X)=#{p≤X : p,p+2 prime}, S_2=2C_2, B(X)=floor(S_2∫₂ˣ dt/log²t). The [unlabelled triangle tower](https://github.com/eliottcassidy2000/math/blob/1e2e3bf3b7b3b9ea83ad8c81896149a23b87e1da/research/dirichlet-grh-unlabelled-optimal-triangle-defect-tower.md) has N=2(A+B)+3 and Δ=|A−B|(|A−B|+1)/2. This note concerns the twin-prime target Δ=o(N²), not the distinct Dirichlet triangle criterion.

## A conditional route through the two-anchor mean of prime triplets

Fix B₀≥0 and set H=floor(X/(log X)^B₀). For X<p≤2X define the third-prime count
```
T_h(X) = #{ p : p,p+2,p+h prime },    H<h≤2H .
```
A single **averaged Hardy–Littlewood prime-triplet estimate** is sufficient:
```
Σ_(H<h≤2H) T_h(X)
 = X/(log X)^3 · Σ_(H<h≤2H) S({0,2,h}) + o(XH/(log X)^3).   (*)
```
No estimate for an individual h, no absolute average of errors, and no full uniform prime-tuples conjecture is needed. The anchors 0 and 2 must be retained. After the following computation (*) is in fact equivalent to the twin-prime deficit, so it is a precise conditional reduction, not an easier estimate proved here.

First, unconditionally, the anchored singular-series mean is S_2+o(1). At p=2 and p=3 the local ratios of the triplet factor to the pair factor have product 3 on two classes mod 6, and 0 on the others. For p≥5 the generic ratio is β_p=p(p−3)/[(p−1)(p−2)]; when p divides h(h−2), multiply it by 1+1/(p−3). Expand that correction over squarefree d dividing h(h−2) and coprime to 6. Each such d imposes 2^ω(d) choices, independent of the mod-6 classes. The total counting error before division by H is O(Σ_(d≤4H²) 2^ω(d)∏_(p|d) 1/(p−3))=O((log H)^C) for an absolute C, by bounding the finite Euler product with Mertens' bound. The main term converges absolutely; each local expected ratio is exactly 1. This uses the standard prime-tuples singular series convention, as in [Kowalski's singular-series averages](https://people.math.ethz.ch/~kowalski/singular-series-distribution.pdf), but retains two fixed anchors rather than averaging all three positions.

Second, sum the prime triples in the opposite order, first over twin anchors p. The number of primes in (p+H,p+2H] is (1+o(1))H/log X uniformly for X<p≤2X by the classical prime-number theorem with its standard exponential error (any fixed B₀ is allowed). Hence
```
Σ_h T_h(X) = (1+o(1)) (H/log X) [A(2X)−A(X)] .
```
Now (*) gives A(2X)−A(X)~S_2 X/log²X; summing dyadic blocks gives the global asymptotic, and the argument reverses. The error scale is signed cancellation at order XH/log³X in a three-prime count on a strip, not just the existence of lots of triples across unrelated shifts. This is analogous to retaining a marked middle index before a matrix contraction: averaging the third position is permitted here, but averaging away the edge of length two changes the target.

## An explicit barrier to using ordinary progression counts alone

There is a set of **synthetic integer labels** P* with no twin pairs at all, whose counting function in every fixed reduced progression differs from that of the actual primes by O_(q,ε)(X^ε) for every ε>0. It can simultaneously avoid every fixed finite set of small prime divisors after a finite initial range (ignoring each divisor's own value). In particular, if the actual primes satisfy Dirichlet-GRH-sized progression bounds, then so does P*. Nevertheless its Hardy–Littlewood triangle deficit satisfies Δ/N²→1/8, not zero. This is a nontransfer for the one-point data, not a claim about what Dirichlet GRH plus the full arithmetic structure of the primes can prove.

Construction: for each stage y≥3 take M_y=lcm(1,…,y) and choose a multiple W_y of M_y with φ(W_y)/W_y≤1/(100M_y), possible by the divergence of the reciprocals of the primes. Take increasing stage starts X_y with X_y>W_y, X_y≥W_y^y, and each X_y a common multiple of W_(y−1) and W_y (choose the stage starts after fixing the W_y). Partition [X_y,X_(y+1)) into full blocks of length W_y. A block contains at most φ(W_y) genuine primes. Replace each by a synthetic label in the same residue mod M_y, in the original order, with successive labels at least 4 apart. Greedily place the first label at least 4 above the block start, then always take the least label in the required residue at least 4 above the previous one. Each placement costs at most M_y+3, hence all fit in the first half of the block; cross-block spacings are also at least 4. Include no labels before the first stage. Every represented prime exceeds y, so its replacement avoids the stage's small prime divisors.

For q fixed, all complete blocks from a sufficiently late stage have exactly the original prime counts in every q-class. In a single incomplete block the discrepancy in absolute value is at most W_y, and the earlier stages supply only a q-dependent constant. Since W_y≤X^(1/y), the claimed error follows. Yet A*(X)=0: with A replaced by A* in the same tower, N∼2B and Δ∼B²/2. Thus even perfect control of one-prime counts at all block boundaries and subpower control in between do not supply the marked correlation. The cancellation still needed in (*) concerns actual prime tuples.

## A known open problem giving the deficit on an unbounded subsequence

A separate, genuinely different conditional route follows from exceptional Dirichlet zeros. Suppose there are primitive real characters of conductors q→∞ with real zeros 1−1/(η log q) and quality η→∞. By [Tao–Teräväinen, Corollary 1.8(i)](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/jlms.12663), the lag-two von Mangoldt correlation is (S_2+o(1))t uniformly for t in their conductor window. For each sufficiently large η take X=q^30 and restrict to X/(log X)^4≤t≤X, which lies in that window. Removing prime powers costs O(√X log³X); the portion below X/(log X)^4 is o(X/log²X) even when counted by its length. On the rest the weights log p log(p+2) equal (1+o(1))log²X uniformly. Thus A(X)~S_2 X/log²X and Δ(X)/N(X)²→0 along these X. It would imply twin-prime infinitude and liminf Δ/N²=0. The available exceptional-zero windows need not cover all large scales, so this is **not** the full bound. It illustrates a parity-sensitive route that is fundamentally different from a one-point Dirichlet GRH estimate.
